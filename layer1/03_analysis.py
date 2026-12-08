"""方向F 第一层分析（MIMIC-IV）：区间配对与累积层面的出入量–体重一致性，以及两种液体过负荷定义的一致性。

差值定义：diff = 体重变化(kg) − 净液体平衡(L，1 L ≈ 1 kg)。
  diff > 0：体重增加多于记录的液体平衡（漏记入量 / 高估出量 / 体重测量误差）
  diff < 0：体重增加少于记录的液体平衡（未计不显性失水 / 漏记出量）

一致性界限采用重复测量的 Bland–Altman 矩估计（Bland & Altman 2007，每人重复次数不等），
置信区间来自以患者为单位的 bootstrap；主分析另用 MixedLM 核对。
"""
import os
import sys

import matplotlib
import numpy as np
import pandas as pd
import psycopg2
import statsmodels.formula.api as smf

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)
RNG = np.random.default_rng(20261106)
N_BOOT = 500

conn = psycopg2.connect(dbname="mimiciv31")


def q(sql):
    return pd.read_sql(sql, conn)


# ---------------------------------------------------------------- 数据
pairs = q("""
SELECT p.pair_id, p.stay_id, p.t1, p.t2, p.wt1, p.wt2, p.gap_h, p.day1, p.day2,
       io.in_ml, io.out_ml, io.uo_ml, io.crrt_uf_ml, io.blood_ml, io.crrt_on,
       io.no_input_rows, io.no_output_rows, io.net_ml,
       cv.tmax_c, cv.loop_diuretic, cv.invasive_vent
FROM fluidf.pairs p
JOIN fluidf.win_io  io ON io.wtype = 'pair' AND io.wid = p.pair_id
JOIN fluidf.win_cov cv ON cv.wtype = 'pair' AND cv.wid = p.pair_id
""")
cum = q("""
SELECT io.wtype, io.stay_id, w.wt_kg AS wt_end, w.icu_day,
       EXTRACT(EPOCH FROM (io.t_end - io.t_start)) / 3600.0 AS gap_h,
       io.in_ml, io.out_ml, io.crrt_uf_ml, io.blood_ml, io.crrt_on, io.net_ml,
       io.no_input_rows, io.no_output_rows, cv.tmax_c
FROM fluidf.win_io io
JOIN fluidf.wt_events w ON w.stay_id = io.stay_id AND w.charttime = io.t_end
JOIN fluidf.win_cov cv ON cv.wtype = io.wtype AND cv.wid = io.wid
WHERE io.wtype IN ('cum_d3', 'cum_d7')
""")
pt = q("SELECT * FROM fluidf.pt_cov")

pairs = pairs.merge(pt, on="stay_id", how="left")
cum = cum.merge(pt, on="stay_id", how="left")

for df, wcol in ((pairs, "wt1"), (cum, "adm_wt_kg")):
    days = df["gap_h"] / 24.0
    fever_factor = 1 + 0.12 * np.clip(df["tmax_c"].fillna(37) - 37, 0, None)
    df["bal_none"] = df["net_ml"] / 1000.0
    df["bal_500"] = (df["net_ml"] - 500 * days) / 1000.0
    df["bal_10kg"] = (df["net_ml"] - 10 * df[wcol] * days * fever_factor) / 1000.0
    df["fever"] = df["tmax_c"] >= 38.3
    df["obese"] = df["bmi"] >= 30

pairs["dW"] = pairs["wt2"] - pairs["wt1"]
pairs["identical"] = pairs["dW"] == 0
pairs["suspicious"] = (pairs["dW"].abs() > 5) | (pairs["dW"].abs() > 0.10 * pairs["wt1"])
# 区间内完全没有入量或完全没有出量记录 → 记录不完整（多为经口进食未记录），主分析剔除
pairs["no_record"] = pairs["no_input_rows"] | pairs["no_output_rows"]
pairs["transfused"] = pairs["blood_ml"] > 0

cum["dW"] = cum["wt_end"] - cum["adm_wt_kg"]
# 累积层面剔除：极端体重变化（>25%）或窗口内无入量/无出量记录
cum["suspicious"] = (cum["dW"].abs() > 0.25 * cum["adm_wt_kg"]) | cum["no_input_rows"] | cum["no_output_rows"]


# ---------------------------------------------------------------- 统计函数
def ba_moments(d, g):
    """重复测量 Bland–Altman（真值随时间变化，重复次数不等）：返回 bias, sd_total, s2_between, s2_within。"""
    codes, g_idx = np.unique(g, return_inverse=True)
    k, n = len(codes), len(d)
    m = np.bincount(g_idx)
    s = np.bincount(g_idx, weights=d)
    means = s / m
    ss_within = np.sum((d - means[g_idx]) ** 2)
    ss_between = np.sum(m * (means - d.mean()) ** 2)
    ms_w = ss_within / (n - k) if n > k else 0.0
    ms_b = ss_between / (k - 1) if k > 1 else 0.0
    divisor = (n ** 2 - np.sum(m ** 2)) / ((k - 1) * n) if k > 1 else 1.0
    s2_b = max((ms_b - ms_w) / divisor, 0.0)
    return d.mean(), np.sqrt(s2_b + ms_w), s2_b, ms_w


def lin_ccc(x, y):
    sxy = np.cov(x, y, bias=True)[0, 1]
    return 2 * sxy / (x.var() + y.var() + (x.mean() - y.mean()) ** 2)


def agreement(df, bal="bal_none", boot=N_BOOT):
    d = (df["dW"] - df[bal]).to_numpy()
    g = df["stay_id"].to_numpy()
    if len(d) < 30:
        return None
    bias, sd, s2b, s2w = ba_moments(d, g)
    res = {
        "n_pairs": len(d), "n_patients": len(np.unique(g)),
        "mean_dW": df["dW"].mean(), "mean_bal": df[bal].mean(),
        "bias": bias, "loa_low": bias - 1.96 * sd, "loa_high": bias + 1.96 * sd,
        "sd_between": np.sqrt(s2b), "sd_within": np.sqrt(s2w),
        "mae": np.abs(d).mean(), "pct_within_1kg": 100 * np.mean(np.abs(d) <= 1),
        "ccc": lin_ccc(df["dW"].to_numpy(), df[bal].to_numpy()),
        "pearson_r": np.corrcoef(df["dW"], df[bal])[0, 1],
    }
    if boot:
        ids = np.unique(g)
        by = {i: idx for i, idx in pd.Series(np.arange(len(g))).groupby(g)}
        bs = []
        for _ in range(boot):
            pick = RNG.choice(ids, size=len(ids), replace=True)
            idx = np.concatenate([by[i] for i in pick])
            gg = np.repeat(np.arange(len(pick)), [len(by[i]) for i in pick])
            b, s, _, _ = ba_moments(d[idx], gg)
            bs.append((b, b - 1.96 * s, b + 1.96 * s))
        bs = np.array(bs)
        lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
        res.update({"bias_ci": f"{lo[0]:.2f} to {hi[0]:.2f}",
                    "loa_low_ci": f"{lo[1]:.2f} to {hi[1]:.2f}",
                    "loa_high_ci": f"{lo[2]:.2f} to {hi[2]:.2f}"})
    return res


def fmt(r):
    return (f"n={r['n_pairs']:,} 对/{r['n_patients']:,} 人 | 偏倚 {r['bias']:+.2f} kg "
            f"| 95% LoA {r['loa_low']:+.2f} 至 {r['loa_high']:+.2f} | MAE {r['mae']:.2f} "
            f"| ±1kg 内 {r['pct_within_1kg']:.1f}% | CCC {r['ccc']:.2f}")


rows = []


def run(label, df, bal="bal_none", boot=N_BOOT, level="interval"):
    r = agreement(df, bal, boot)
    if r is None:
        return
    r.update({"analysis": label, "balance": bal, "level": level})
    rows.append(r)
    print(f"{label:<48} {fmt(r)}", flush=True)


# ---------------------------------------------------------------- 第一层：区间配对
in_window = pairs["gap_h"].between(12, 36)
main_mask = in_window & ~pairs["suspicious"] & ~pairs["identical"] & ~pairs["no_record"]
main = pairs[main_mask]

print("\n== 配对筛选 ==")
print(f"全部 ≤48h 配对 {len(pairs):,}；12–36h {in_window.sum():,}；"
      f"其中可疑跳变 {(in_window & pairs['suspicious']).sum():,}，"
      f"与前值相同 {(in_window & pairs['identical']).sum():,}，"
      f"无入量或无出量记录 {(in_window & pairs['no_record']).sum():,}；主分析 {len(main):,} 对 / {main['stay_id'].nunique():,} 人")

print("\n== 主分析与不显性失水假设 ==")
run("主分析：不校正不显性失水", main, "bal_none")
run("不显性失水 500 mL/天", main, "bal_500")
run("不显性失水 10 mL/kg/天（发热上调）", main, "bal_10kg")

# MixedLM 核对
mm = main.assign(diff=main["dW"] - main["bal_none"])
fit = smf.mixedlm("diff ~ 1", mm, groups=mm["stay_id"]).fit(reml=True)
sd_mm = np.sqrt(fit.cov_re.iloc[0, 0] + fit.scale)
print(f"MixedLM 核对：偏倚 {fit.params['Intercept']:+.2f}，LoA {fit.params['Intercept'] - 1.96 * sd_mm:+.2f} 至 "
      f"{fit.params['Intercept'] + 1.96 * sd_mm:+.2f}")

print("\n== 分层（主分析口径） ==")
strata = {
    "CRRT": main["crrt_on"],
    "袢利尿剂": main["loop_diuretic"],
    "发热 (Tmax≥38.3)": main["fever"],
    "有创通气": main["invasive_vent"],
    "术后（外科服务）": main["surgical"].fillna(False).astype(bool),
    "肥胖 (BMI≥30)": main["obese"],
}
for name, m in strata.items():
    m = m.fillna(False).astype(bool)
    run(f"{name}：是", main[m], boot=200)
    run(f"{name}：否", main[~m], boot=200)
for unit, sub in main.groupby("first_careunit"):
    if sub["stay_id"].nunique() >= 200:
        run(f"ICU：{unit}", sub, boot=200)

print("\n== 敏感性分析 ==")
run("排除 CRRT", main[~main["crrt_on"]], boot=200)
run("排除区间内输血", main[~main["transfused"]], boot=200)
run("配对区间 18–30h", pairs[pairs["gap_h"].between(18, 30) & ~pairs["suspicious"]
                            & ~pairs["identical"] & ~pairs["no_record"]], boot=200)
run("保留可疑体重值", pairs[in_window & ~pairs["identical"] & ~pairs["no_record"]], boot=200)
run("保留与前值相同的体重", pairs[in_window & ~pairs["suspicious"] & ~pairs["no_record"]], boot=200)
run("保留无入量或无出量记录的区间", pairs[in_window & ~pairs["suspicious"] & ~pairs["identical"]], boot=200)
run("保留全部（不剔除任何配对）", pairs[in_window], boot=200)

# ---------------------------------------------------------------- 累积层面
print("\n== 累积：入科体重 → 第 3 / 7 天 ==")
for wt in ("cum_d3", "cum_d7"):
    c = cum[(cum["wtype"] == wt) & cum["adm_wt_kg"].notna() & ~cum["suspicious"]]
    for bal in ("bal_none", "bal_500", "bal_10kg"):
        run(f"累积 {wt[-2:]}（{bal}）", c, bal, boot=200, level=wt)
    run(f"累积 {wt[-2:]}，排除 CRRT（bal_none）", c[~c["crrt_on"]], "bal_none", boot=200, level=wt)

# ---------------------------------------------------------------- 液体过负荷定义一致性
print("\n== 液体过负荷定义一致性（kappa） ==")
fo_rows = []
for wt in ("cum_d3", "cum_d7"):
    c = cum[(cum["wtype"] == wt) & cum["adm_wt_kg"].notna() & ~cum["suspicious"]].copy()
    for thr in (0.05, 0.10):
        io_fo = c["net_ml"] / (c["adm_wt_kg"] * 1000) >= thr
        wt_fo = c["dW"] / c["adm_wt_kg"] >= thr
        n = len(c)
        a, b_, c_, d_ = (io_fo & wt_fo).sum(), (io_fo & ~wt_fo).sum(), (~io_fo & wt_fo).sum(), (~io_fo & ~wt_fo).sum()
        po = (a + d_) / n
        pe = ((a + b_) * (a + c_) + (c_ + d_) * (b_ + d_)) / n ** 2
        kappa = (po - pe) / (1 - pe)
        r = {"day": wt[-2:], "threshold": thr, "n": n,
             "io_fo_pct": 100 * io_fo.mean(), "wt_fo_pct": 100 * wt_fo.mean(),
             "both": a, "io_only": b_, "wt_only": c_, "neither": d_,
             "kappa": kappa, "reclassified_pct": 100 * (b_ + c_) / n,
             "io_fo_mort28": 100 * c.loc[io_fo, "death_28d"].mean(),
             "wt_fo_mort28": 100 * c.loc[wt_fo, "death_28d"].mean(),
             "no_fo_mort28": 100 * c.loc[~io_fo & ~wt_fo, "death_28d"].mean()}
        fo_rows.append(r)
        print(f"{wt[-2:]} 阈值 {int(thr * 100)}%：n={n:,}，出入量定义 {r['io_fo_pct']:.1f}% vs 体重定义 {r['wt_fo_pct']:.1f}%，"
              f"两者都是 {a}，仅出入量 {b_}，仅体重 {c_}；kappa {kappa:.2f}，重新分类 {r['reclassified_pct']:.1f}%；"
              f"28 天死亡率 仅看定义：出入量 FO {r['io_fo_mort28']:.1f}% / 体重 FO {r['wt_fo_mort28']:.1f}% / 均无 {r['no_fo_mort28']:.1f}%")

# ---------------------------------------------------------------- 输出
pd.DataFrame(rows).to_csv(os.path.join(OUT, "layer1_agreement.csv"), index=False, encoding="utf-8-sig")
pd.DataFrame(fo_rows).to_csv(os.path.join(OUT, "layer1_fo_kappa.csv"), index=False, encoding="utf-8-sig")

fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
for ax, (title, df, bal) in zip(axes, [("Interval pairs (12–36 h)", main, "bal_none"),
                                       ("Cumulative to day 3", cum[(cum["wtype"] == "cum_d3") & cum["adm_wt_kg"].notna()
                                                                    & ~cum["suspicious"]], "bal_none")]):
    mean_ = (df["dW"] + df[bal]) / 2
    diff_ = df["dW"] - df[bal]
    ax.hexbin(mean_.clip(-8, 8), diff_.clip(-10, 10), gridsize=60, bins="log", cmap="Blues", mincnt=1)
    b, sd, _, _ = ba_moments(diff_.to_numpy(), df["stay_id"].to_numpy())
    for y, ls in ((b, "-"), (b - 1.96 * sd, "--"), (b + 1.96 * sd, "--")):
        ax.axhline(y, color="#b03a2e", ls=ls, lw=1)
    ax.axhline(0, color="grey", lw=0.6)
    ax.set_title(title)
    ax.set_xlabel("Mean of weight change and fluid balance (kg)")
    ax.set_ylabel("Weight change − fluid balance (kg)")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "layer1_bland_altman.png"), dpi=200)
print("\n结果已写入", OUT)
sys.stdout.flush()
