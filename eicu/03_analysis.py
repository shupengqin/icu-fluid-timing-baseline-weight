"""方向F eICU 复制：第一层（一致性）、液体过负荷定义一致性、第三层（landmark）与第 0 天基线敏感性分析。

口径与 MIMIC 脚本（layer1/03_analysis.py、05_layer3.py、06/07）一致，差别：
  * 严重度用 APACHE IVa（MIMIC 用首日 SOFA）
  * 结局为入科后 28 天内院内死亡
  * 多中心：结局模型加医院固定效应，标准误按医院聚类
"""
import os
import warnings

import matplotlib
import numpy as np
import pandas as pd
import psycopg2
import statsmodels.api as sm
import statsmodels.formula.api as smf

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

warnings.filterwarnings("ignore")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)
RNG = np.random.default_rng(20261109)
conn = psycopg2.connect(dbname="eicu")


def q(sql):
    return pd.read_sql(sql, conn)


def ba_moments(d, g):
    codes, g_idx = np.unique(g, return_inverse=True)
    k, n = len(codes), len(d)
    m = np.bincount(g_idx)
    means = np.bincount(g_idx, weights=d) / m
    ms_w = np.sum((d - means[g_idx]) ** 2) / (n - k) if n > k else 0.0
    ms_b = np.sum(m * (means - d.mean()) ** 2) / (k - 1)
    divisor = (n ** 2 - np.sum(m ** 2)) / ((k - 1) * n)
    s2_b = max((ms_b - ms_w) / divisor, 0.0)
    return d.mean(), np.sqrt(s2_b + ms_w)


def agreement(label, df, bal="bal_none", boot=200, level="interval"):
    d = (df["dW"] - df[bal]).to_numpy()
    g = df["patientunitstayid"].to_numpy()
    if len(d) < 30:
        return
    b, sd = ba_moments(d, g)
    ids = np.unique(g)
    by = pd.Series(np.arange(len(g))).groupby(g).indices
    bs = []
    for _ in range(boot):
        pick = RNG.choice(ids, size=len(ids), replace=True)
        idx = np.concatenate([by[i] for i in pick])
        gg = np.repeat(np.arange(len(pick)), [len(by[i]) for i in pick])
        bb, ss = ba_moments(d[idx], gg)
        bs.append(bb)
    lo, hi = np.percentile(bs, [2.5, 97.5])
    x, y = df["dW"].to_numpy(), df[bal].to_numpy()
    ccc = 2 * np.cov(x, y, bias=True)[0, 1] / (x.var() + y.var() + (x.mean() - y.mean()) ** 2)
    r = {"analysis": label, "level": level, "balance": bal, "n_pairs": len(d), "n_patients": len(ids),
         "bias": b, "bias_ci": f"{lo:.2f} to {hi:.2f}", "loa_low": b - 1.96 * sd, "loa_high": b + 1.96 * sd,
         "mae": np.abs(d).mean(), "pct_within_1kg": 100 * np.mean(np.abs(d) <= 1),
         "pct_within_2kg": 100 * np.mean(np.abs(d) <= 2), "ccc": ccc}
    AGR.append(r)
    print(f"{label:<46} n={len(d):,}/{len(ids):,} 偏倚 {b:+.2f} ({r['bias_ci']}) LoA {r['loa_low']:+.2f} 至 "
          f"{r['loa_high']:+.2f} MAE {r['mae']:.2f} ±1kg {r['pct_within_1kg']:.1f}% CCC {ccc:.2f}", flush=True)


AGR, FO, L3 = [], [], []

# ================================================================ 入科体重可靠性
rel = q("""
SELECT c.admissionweight AS aw, w.wt_kg AS wt0, w.off / 60.0 AS gap_h
FROM fluidf.cohort c
JOIN (SELECT DISTINCT ON (patientunitstayid) patientunitstayid, off, wt_kg FROM fluidf.wt_raw
      WHERE off < 1440 ORDER BY patientunitstayid, off) w USING (patientunitstayid)
WHERE c.admissionweight BETWEEN 30 AND 250
""")
rel["d"] = rel["wt0"] - rel["aw"]
print(f"\n== 入科体重 vs 第 0 天首次护理称重（完整医院，n={len(rel):,}，间隔中位数 {rel['gap_h'].median():.1f}h）==")
print(f"完全相同 {100 * (rel['d'].abs() < 0.05).mean():.1f}%，|差|>2 kg {100 * (rel['d'].abs() > 2).mean():.1f}%，"
      f"|差|>5 kg {100 * (rel['d'].abs() > 5).mean():.1f}%，差值 SD {rel['d'].std():.2f} kg，"
      f"中位数绝对差 {rel['d'].abs().median():.2f} kg")

# ================================================================ 第一层：区间配对
pairs = q("""
SELECT p.pair_id, p.patientunitstayid, p.wt1, p.wt2, p.gap_h,
       io.net_ml, io.dial_ml, io.no_input_rows, io.no_output_rows, io.transfused, io.crrt_on,
       cv.tmax_c, cv.loop_diuretic, cv.invasive_vent, cv.dialysis_tx,
       c.hospitalid, c.unittype, c.unitadmitsource, c.admissionweight, c.admissionheight
FROM fluidf.pairs p
JOIN fluidf.win_io io  ON io.wtype = 'pair' AND io.wid = p.pair_id
JOIN fluidf.win_cov cv ON cv.wtype = 'pair' AND cv.wid = p.pair_id
JOIN fluidf.cohort c ON c.patientunitstayid = p.patientunitstayid
""")
pairs["dW"] = pairs["wt2"] - pairs["wt1"]
days = pairs["gap_h"] / 24
pairs["bal_none"] = pairs["net_ml"] / 1000
pairs["bal_500"] = (pairs["net_ml"] - 500 * days) / 1000
ff = 1 + 0.12 * np.clip(pairs["tmax_c"].fillna(37) - 37, 0, None)
pairs["bal_10kg"] = (pairs["net_ml"] - 10 * pairs["wt1"] * days * ff) / 1000
pairs["identical"] = pairs["dW"] == 0
pairs["suspicious"] = (pairs["dW"].abs() > 5) | (pairs["dW"].abs() > 0.10 * pairs["wt1"])
pairs["no_record"] = pairs["no_input_rows"] | pairs["no_output_rows"]
pairs["fever"] = pairs["tmax_c"] >= 38.3
pairs["surgical"] = pairs["unitadmitsource"].isin(["Operating Room", "Recovery Room", "PACU"])
h = pairs["admissionheight"].where(pairs["admissionheight"].between(120, 220))
pairs["obese"] = pairs["admissionweight"] / (h / 100) ** 2 >= 30
pairs["dialysis"] = pairs["crrt_on"] | pairs["dialysis_tx"]

inw = pairs["gap_h"].between(12, 36)
main = pairs[inw & ~pairs["suspicious"] & ~pairs["identical"] & ~pairs["no_record"]]
print(f"\n== 第一层：区间配对 ==\n≤48h 配对 {len(pairs):,}；12–36h {inw.sum():,}；可疑跳变 {(inw & pairs['suspicious']).sum():,}，"
      f"与前值相同 {(inw & pairs['identical']).sum():,}，无入量或无出量记录 {(inw & pairs['no_record']).sum():,}；"
      f"主分析 {len(main):,} 对 / {main['patientunitstayid'].nunique():,} 人 / {main['hospitalid'].nunique()} 家医院")
agreement("主分析：不校正不显性失水", main, "bal_none", boot=500)
agreement("不显性失水 500 mL/天", main, "bal_500")
agreement("不显性失水 10 mL/kg/天（发热上调）", main, "bal_10kg")
for name, col in (("透析/CRRT", "dialysis"), ("袢利尿剂", "loop_diuretic"), ("发热 Tmax≥38.3", "fever"),
                  ("机械通气", "invasive_vent"), ("术后", "surgical"), ("肥胖 BMI≥30", "obese")):
    m = main[col].fillna(False).astype(bool)
    agreement(f"{name}：是", main[m])
    agreement(f"{name}：否", main[~m])
for u, sub in main.groupby("unittype"):
    if sub["patientunitstayid"].nunique() >= 150:
        agreement(f"ICU：{u}", sub)
hosp_bias = main.assign(diff=main["dW"] - main["bal_none"]).groupby("hospitalid")["diff"].agg(["mean", "std", "size"])
hosp_bias = hosp_bias[hosp_bias["size"] >= 100]
print(f"医院间（≥100 对的 {len(hosp_bias)} 家）：偏倚范围 {hosp_bias['mean'].min():+.2f} 至 {hosp_bias['mean'].max():+.2f} kg，"
      f"差值 SD 范围 {hosp_bias['std'].min():.2f}–{hosp_bias['std'].max():.2f} kg")
agreement("排除透析/CRRT", main[~main["dialysis"]])
agreement("排除区间内输血", main[~main["transfused"]])
agreement("配对区间 18–30h", pairs[pairs["gap_h"].between(18, 30) & ~pairs["suspicious"] & ~pairs["identical"] & ~pairs["no_record"]])
agreement("保留可疑体重值", pairs[inw & ~pairs["identical"] & ~pairs["no_record"]])
agreement("保留与前值相同的体重", pairs[inw & ~pairs["suspicious"] & ~pairs["no_record"]])
agreement("保留无入量或无出量记录的区间", pairs[inw & ~pairs["suspicious"] & ~pairs["identical"]])

# ================================================================ 累积
cum = q("""
SELECT io.wtype, io.patientunitstayid, w.wt_kg AS wt_end, c.admissionweight AS adm_wt_kg,
       (io.t_end - io.t_start) / 60.0 AS gap_h, io.net_ml, io.no_input_rows, io.no_output_rows, io.crrt_on
FROM fluidf.win_io io
JOIN fluidf.cohort c USING (patientunitstayid)
JOIN fluidf.wt_events w ON w.patientunitstayid = io.patientunitstayid AND w.off = io.t_end
WHERE io.wtype IN ('cum_d3', 'cum_d7') AND c.admissionweight BETWEEN 30 AND 250
""")
cum["dW"] = cum["wt_end"] - cum["adm_wt_kg"]
cum["bal_none"] = cum["net_ml"] / 1000
cum["bal_500"] = (cum["net_ml"] - 500 * cum["gap_h"] / 24) / 1000
cum = cum[~((cum["dW"].abs() > 0.25 * cum["adm_wt_kg"]) | cum["no_input_rows"] | cum["no_output_rows"])]
c0 = q("""
SELECT io.patientunitstayid, w0.wt_kg AS wt0, w3.wt_kg AS wt3, (io.t_end - io.t_start) / 60.0 AS gap_h,
       io.net_ml, io.no_input_rows, io.no_output_rows, io.crrt_on
FROM fluidf.win_io io
JOIN fluidf.wt_events w0 ON w0.patientunitstayid = io.patientunitstayid AND w0.icu_day = 0
JOIN fluidf.wt_events w3 ON w3.patientunitstayid = io.patientunitstayid AND w3.icu_day = 2
WHERE io.wtype = 'cum0_d3'
""")
c0["dW"] = c0["wt3"] - c0["wt0"]
c0["bal_none"] = c0["net_ml"] / 1000
c0["bal_500"] = (c0["net_ml"] - 500 * c0["gap_h"] / 24) / 1000
c0 = c0[~((c0["dW"].abs() > 0.25 * c0["wt0"]) | c0["no_input_rows"] | c0["no_output_rows"])]
print("\n== 累积 ==")
for wt in ("cum_d3", "cum_d7"):
    s = cum[cum["wtype"] == wt]
    agreement(f"累积 {wt[-2:]}：入科体重起点", s, "bal_none", level=wt)
    agreement(f"累积 {wt[-2:]}：入科体重起点，500 mL/天", s, "bal_500", level=wt)
same = cum[(cum["wtype"] == "cum_d3") & cum["patientunitstayid"].isin(c0["patientunitstayid"])]
agreement("累积 d3：入科体重起点（与第0天起点同一批患者）", same, "bal_none", level="cum_d3")
agreement("累积 d3：第 0 天实测体重起点", c0, "bal_none", level="cum0_d3")
agreement("累积 d3：第 0 天起点，500 mL/天", c0, "bal_500", level="cum0_d3")
agreement("累积 d3：第 0 天起点，排除透析", c0[~c0["crrt_on"]], "bal_none", level="cum0_d3")

# ================================================================ 液体过负荷定义一致性（第 3 天）
print("\n== 液体过负荷定义一致性 ==")
for wt in ("cum_d3", "cum_d7"):
    s = cum[cum["wtype"] == wt]
    for thr in (0.05, 0.10):
        io_fo = s["net_ml"] / (s["adm_wt_kg"] * 1000) >= thr
        wt_fo = s["dW"] / s["adm_wt_kg"] >= thr
        n = len(s)
        a, b_, c_, d_ = (io_fo & wt_fo).sum(), (io_fo & ~wt_fo).sum(), (~io_fo & wt_fo).sum(), (~io_fo & ~wt_fo).sum()
        po = (a + d_) / n
        pe = ((a + b_) * (a + c_) + (c_ + d_) * (b_ + d_)) / n ** 2
        k = (po - pe) / (1 - pe)
        FO.append({"day": wt[-2:], "threshold": thr, "n": n, "io_fo_pct": 100 * io_fo.mean(),
                   "wt_fo_pct": 100 * wt_fo.mean(), "io_only": b_, "wt_only": c_, "kappa": k,
                   "reclassified_pct": 100 * (b_ + c_) / n})
        print(f"{wt[-2:]} 阈值 {int(thr * 100)}%：n={n:,}，出入量 FO {100 * io_fo.mean():.1f}% vs 体重 FO {100 * wt_fo.mean():.1f}%，"
              f"kappa {k:.2f}，重新分类 {100 * (b_ + c_) / n:.1f}%")

# ================================================================ 第三层：landmark
d = q("SELECT * FROM fluidf.lm_cov")
n_all = len(d)
d = d[~(d["no_input72"].fillna(True) | d["no_output72"].fillna(True))].copy()
d["io_pct"] = 100 * d["net72_ml"] / (d["adm_wt_kg"] * 1000)
d["wt_pct"] = 100 * (d["wt_d3"] - d["adm_wt_kg"]) / d["adm_wt_kg"]
d["weighed"] = d["wt_d3"].notna() & (d["wt_pct"].abs() <= 25)
d["death"] = d["death_28d"].astype(int)
d["male"] = (d["gender"] == "Male").astype(int)
for b in ("sepsis", "vent72", "vaso72", "crrt72", "loop72", "surgical"):
    d[b] = d[b].fillna(False).astype(int)
top = d["unittype"].value_counts().index[:5]
d["unit"] = np.where(d["unittype"].isin(top), d["unittype"], "Other")
for c in ("apache", "lactate_max", "creatinine_max", "albumin_min", "bmi", "age"):
    d[c + "_miss"] = d[c].isna().astype(int)
    d[c] = d[c].fillna(d[c].median())
d["lactate_max"] = d["lactate_max"].clip(upper=15)
d["creatinine_max"] = d["creatinine_max"].clip(upper=10)
d["bmi"] = d["bmi"].clip(15, 60)
d["hosp"] = d["hospitalid"].astype(str)
COV = ("age + male + apache + apache_miss + sepsis + vent72 + vaso72 + crrt72 + loop72 + surgical + C(unit)"
       " + lactate_max + lactate_max_miss + creatinine_max + albumin_min + albumin_min_miss + bmi + bmi_miss + C(hosp)")
W = d[d["weighed"]].copy()
print(f"\n== 第三层 ==\nlandmark {n_all:,} 人；出入量完整 {len(d):,} 人（{d['hospitalid'].nunique()} 家医院）；"
      f"第 3 天被称重 {len(W):,} 人（{100 * len(W) / len(d):.1f}%）；"
      f"28 天院内死亡率 全体 {100 * d['death'].mean():.1f}% / 被称重 {100 * W['death'].mean():.1f}% / "
      f"未被称重 {100 * d.loc[~d['weighed'], 'death'].mean():.1f}%")


def logit(df, expo, weights=None, cluster=True):
    f = f"death ~ {expo} + {COV}"
    mod = smf.glm(f, df, family=sm.families.Binomial(), var_weights=weights)
    if cluster:
        m = mod.fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(df["hosp"])[0]})
    else:
        m = mod.fit()
    b, se = m.params[expo], m.bse[expo]
    return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)


def ipw(df_all):
    m = smf.glm(f"weighed ~ io_pct + {COV}", df_all.assign(weighed=df_all["weighed"].astype(int)),
                family=sm.families.Binomial()).fit()
    p = m.predict(df_all)
    w = (df_all["weighed"].mean() / p)[df_all["weighed"]]
    lo, hi = np.percentile(w, [1, 99])
    return w.clip(lo, hi), m


def rep(label, est, n, note=""):
    L3.append({"analysis": label, "n": n, "OR": est[0], "ci_low": est[1], "ci_high": est[2], "note": note})
    print(f"{label:<52} n={n:>6,}  OR {est[0]:.2f} ({est[1]:.2f}–{est[2]:.2f}) {note}", flush=True)


def expo(df, thr):
    return df.assign(io_fo=(df["io_pct"] >= thr).astype(int), wt_fo=(df["wt_pct"] >= thr).astype(int),
                     io_5=df["io_pct"] / 5, wt_5=df["wt_pct"] / 5)


for thr in (10, 5):
    dd, WW = expo(d, thr), expo(W, thr)
    t = f"[阈值 {thr}%]"
    print(f"{t} W 中出入量 FO {100 * WW['io_fo'].mean():.1f}%，体重 FO {100 * WW['wt_fo'].mean():.1f}%")
    rep(f"{t} W：出入量定义", logit(WW, "io_fo"), len(WW))
    rep(f"{t} W：体重定义", logit(WW, "wt_fo"), len(WW))
    rep(f"{t} L：出入量定义", logit(dd, "io_fo"), len(dd))
    w, _ = ipw(dd)
    rep(f"{t} W + IPW：出入量定义", logit(WW, "io_fo", w.values), len(WW))
    rep(f"{t} W + IPW：体重定义", logit(WW, "wt_fo", w.values), len(WW))
    m = smf.glm(f"death ~ io_fo + wt_fo + {COV}", WW, family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": pd.factorize(WW["hosp"])[0]})
    for e in ("io_fo", "wt_fo"):
        rep(f"{t} W 同时纳入：{e}", (np.exp(m.params[e]), np.exp(m.params[e] - 1.96 * m.bse[e]),
                                     np.exp(m.params[e] + 1.96 * m.bse[e])), len(WW))
WW = expo(W, 10)
rep("W：出入量 % 每 5%", logit(WW, "io_5"), len(WW))
rep("W：体重变化 % 每 5%", logit(WW, "wt_5"), len(WW))
rep("L：出入量 % 每 5%", logit(expo(d, 10), "io_5"), len(d))

print("\n患者 bootstrap（200 次）：")
dd = expo(d, 10)
bs = []
for _ in range(200):
    s = dd.iloc[RNG.integers(0, len(dd), len(dd))]
    sw = s[s["weighed"]]
    try:
        o1 = logit(sw, "io_5", cluster=False)[0]
        o2 = logit(sw, "wt_5", cluster=False)[0]
        o3 = logit(s, "io_5", cluster=False)[0]
        bs.append((o1, o2, o3))
    except Exception:
        continue
bs = np.array(bs)
for name, a, b in (("OR 比值 出入量/体重（W，每5%）", 0, 1), ("OR 比值 出入量 L/W（每5%）", 2, 0)):
    r = bs[:, a] / bs[:, b]
    lo, hi = np.percentile(r, [2.5, 97.5])
    p = 2 * min((r <= 1).mean(), (r >= 1).mean())
    rep(f"bootstrap {name}", (np.median(r), lo, hi), len(bs), f"p≈{p:.3f}")

print("\n被称重的决定因素（L，校正 OR）：")
_, wm = ipw(dd)
for v in ("io_pct", "age", "apache", "vent72", "vaso72", "crrt72", "loop72", "surgical", "sepsis", "bmi"):
    b, se = wm.params[v], wm.bse[v]
    rep(f"被称重决定因素：{v}", (np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)), len(dd), "layer2 preview")

# 第 0 天实测体重基线
z = d[d["wt0"].notna() & d["wt_d3"].notna() & ~(d["no_in0"].fillna(True) | d["no_out0"].fillna(True))].copy()
z["wt0_pct"] = 100 * (z["wt_d3"] - z["wt0"]) / z["wt0"]
z["io0_pct"] = 100 * z["net0_ml"] / (z["wt0"] * 1000)
z = z[(z["wt0_pct"].abs() <= 25) & (z["wt_pct"].abs() <= 25)]
print(f"\n第 0 天基线敏感性分析：n={len(z):,}，28 天死亡率 {100 * z['death'].mean():.1f}%，"
      f"r(体重变化, 平衡) 第0天基线 {np.corrcoef(z['wt0_pct'], z['io0_pct'])[0, 1]:.2f} / "
      f"入科体重基线 {np.corrcoef(z['wt_pct'], z['io_pct'])[0, 1]:.2f}")
for label, v in (("第0天基线：体重变化 每5%", "wt0_pct"), ("第0天基线：同窗口净平衡 每5%", "io0_pct"),
                 ("入科体重基线：体重变化 每5%（同一批）", "wt_pct"), ("入科体重基线：0–72h 平衡 每5%（同一批）", "io_pct")):
    rep(label, logit(z.assign(x=z[v] / 5), "x"), len(z))

pd.DataFrame(AGR).to_csv(os.path.join(OUT, "eicu_layer1_agreement.csv"), index=False, encoding="utf-8-sig")
pd.DataFrame(FO).to_csv(os.path.join(OUT, "eicu_fo_kappa.csv"), index=False, encoding="utf-8-sig")
pd.DataFrame(L3).to_csv(os.path.join(OUT, "eicu_layer3.csv"), index=False, encoding="utf-8-sig")

fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
cd3 = cum[cum["wtype"] == "cum_d3"]
for ax, (title, df, xl, yl) in zip(axes, [("A  Interval pairs (12–36 h)", main, 8, 10),
                                          ("B  Cumulative, admission weight → day 3", cd3, 20, 25),
                                          ("C  Cumulative, measured day-0 weight → day 3", c0, 20, 25)]):
    mean_ = (df["dW"] + df["bal_none"]) / 2
    diff_ = df["dW"] - df["bal_none"]
    inside = mean_.between(-xl, xl) & diff_.between(-yl, yl)
    ax.hexbin(mean_[inside], diff_[inside], gridsize=55, bins="log", cmap="Blues", mincnt=1, extent=(-xl, xl, -yl, yl))
    b, sd = ba_moments(diff_.to_numpy(), df["patientunitstayid"].to_numpy())
    for y, ls in ((b, "-"), (b - 1.96 * sd, "--"), (b + 1.96 * sd, "--")):
        ax.axhline(y, color="#b03a2e", ls=ls, lw=1)
    ax.axhline(0, color="grey", lw=0.6)
    ax.set_xlim(-xl, xl)
    ax.set_ylim(-yl, yl)
    ax.set_title(title, fontsize=11, loc="left")
    ax.set_xlabel("Mean of weight change and fluid balance (kg)")
    ax.set_ylabel("Weight change − fluid balance (kg)")
    ax.text(0.02, 0.03, f"n = {len(df):,}; {100 * (~inside).mean():.1f}% outside axes\n"
                        f"bias {b:+.2f}, LoA {b - 1.96 * sd:+.1f} to {b + 1.96 * sd:+.1f} kg",
            transform=ax.transAxes, fontsize=8.5, va="bottom")
fig.suptitle("eICU-CRD (30 hospitals with complete intake/output charting)", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "eicu_bland_altman.png"), dpi=200)
print("\n结果已写入", OUT)
