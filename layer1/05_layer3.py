"""方向F 第三层（MIMIC-IV）：第 3 天 landmark，两种液体过负荷定义与 28 天死亡的关联。

人群
  L：72h 时仍在 ICU 且存活、有有效入科体重、0–72h 出入量记录完整（有入量和出量记录）
  W：L 中第 3 个 ICU 日（48–72h）有每日体重、且体重变化 ≤25% 的患者
暴露
  io_fo：0–72h 累积净平衡 ≥ 入科体重的 10%
  wt_fo：第 3 天体重比入科体重增加 ≥ 10%
分析
  1. W 中分别估计两种定义的校正 OR，并以患者 bootstrap 估计 OR 比值（io/wt）的 CI
  2. 出入量定义在 L（全体）与 W（被称重者）中的 OR 比较 → 只分析被称重者带来的选择偏倚
  3. 对"是否在第 3 天被称重"做逆概率加权（稳定化、1/99 百分位截断），重估 W 中的两种 OR
  4. 连续暴露（每增加 5%）、阈值 5%、排除 CRRT、Cox 模型（landmark 至入科后 28 天）
"""
import os
import warnings

import numpy as np
import pandas as pd
import psycopg2
import statsmodels.api as sm
import statsmodels.formula.api as smf
from lifelines import CoxPHFitter

warnings.filterwarnings("ignore")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
RNG = np.random.default_rng(20261109)
N_BOOT = 300

conn = psycopg2.connect(dbname="mimiciv31")
d = pd.read_sql("SELECT * FROM fluidf.lm_cov", conn)

# ---------------------------------------------------------------- 变量
n_all = len(d)
d = d[~(d["no_input72"] | d["no_output72"])].copy()
print(f"landmark 人群：{n_all:,} 人；剔除 0–72h 无入量或无出量记录后 {len(d):,} 人")

d["io_pct"] = 100 * d["net72_ml"] / (d["adm_wt_kg"] * 1000)
d["wt_pct"] = 100 * (d["wt_d3"] - d["adm_wt_kg"]) / d["adm_wt_kg"]
d["weighed"] = d["wt_d3"].notna() & (d["wt_pct"].abs() <= 25)
d["death"] = d["death_28d"].astype(int)
d["male"] = (d["gender"] == "M").astype(int)
for b in ("sepsis3", "vent72", "vaso72", "crrt72", "loop72"):
    d[b] = d[b].astype(int)
d["surgical"] = d["surgical"].fillna(False).astype(int)
top_units = d["first_careunit"].value_counts().index[:6]
d["unit"] = np.where(d["first_careunit"].isin(top_units), d["first_careunit"], "Other")
for c in ("lactate_max", "creatinine_max", "albumin_min", "bmi", "sofa_d1", "charlson"):
    d[c + "_miss"] = d[c].isna().astype(int)
    d[c] = d[c].fillna(d[c].median())
d["lactate_max"] = d["lactate_max"].clip(upper=15)
d["creatinine_max"] = d["creatinine_max"].clip(upper=10)
d["bmi"] = d["bmi"].clip(15, 60)

COV = ("age + male + sofa_d1 + charlson + sepsis3 + vent72 + vaso72 + crrt72 + loop72 + surgical + C(unit)"
       " + lactate_max + lactate_max_miss + creatinine_max + albumin_min + albumin_min_miss + bmi + bmi_miss")

W = d[d["weighed"]].copy()
print(f"其中第 3 天被称重（且变化 ≤25%）：{len(W):,} 人（{100 * len(W) / len(d):.1f}%）；"
      f"28 天死亡率：全体 {100 * d['death'].mean():.1f}%，被称重者 {100 * W['death'].mean():.1f}%，"
      f"未被称重者 {100 * d.loc[~d['weighed'], 'death'].mean():.1f}%")


def add_expo(df, thr):
    df = df.copy()
    df["io_fo"] = (df["io_pct"] >= thr).astype(int)
    df["wt_fo"] = (df["wt_pct"] >= thr).astype(int)
    df["io_5"] = df["io_pct"] / 5
    df["wt_5"] = df["wt_pct"] / 5
    return df


def logit_or(df, expo, weights=None):
    f = f"death ~ {expo} + {COV}"
    if weights is None:
        m = smf.glm(f, df, family=sm.families.Binomial()).fit()
    else:
        m = smf.glm(f, df, family=sm.families.Binomial(), freq_weights=None, var_weights=weights).fit(cov_type="HC0")
    b, se = m.params[expo], m.bse[expo]
    return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)


def ipw(df_all):
    """在 L 中估计被称重概率（基线协变量 + 0–72h 出入量百分比），返回 W 的稳定化权重。"""
    m = smf.glm(f"weighed ~ io_pct + {COV}", df_all.assign(weighed=df_all["weighed"].astype(int)),
                family=sm.families.Binomial()).fit()
    p = m.predict(df_all)
    w = df_all["weighed"].mean() / p
    w = w[df_all["weighed"]]
    lo, hi = np.percentile(w, [1, 99])
    return w.clip(lo, hi), m


rows = []


def report(label, est, n, extra=""):
    o, lo, hi = est
    rows.append({"analysis": label, "n": n, "OR": o, "ci_low": lo, "ci_high": hi, "note": extra})
    print(f"{label:<58} n={n:>6,}  OR {o:.2f} ({lo:.2f}–{hi:.2f}) {extra}", flush=True)


# ---------------------------------------------------------------- 主分析（阈值 10%）
for thr in (10, 5):
    dd, WW = add_expo(d, thr), add_expo(W, thr)
    tag = f"[阈值 {thr}%]"
    print(f"\n== {tag} 暴露比例：W 中出入量 FO {100 * WW['io_fo'].mean():.1f}%，体重 FO {100 * WW['wt_fo'].mean():.1f}%；"
          f"L 中出入量 FO {100 * dd['io_fo'].mean():.1f}% ==")
    report(f"{tag} W：出入量定义", logit_or(WW, "io_fo"), len(WW))
    report(f"{tag} W：体重定义", logit_or(WW, "wt_fo"), len(WW))
    report(f"{tag} L（全体）：出入量定义", logit_or(dd, "io_fo"), len(dd))
    w, _ = ipw(dd)
    report(f"{tag} W + IPW：出入量定义", logit_or(WW, "io_fo", w.values), len(WW))
    report(f"{tag} W + IPW：体重定义", logit_or(WW, "wt_fo", w.values), len(WW))
    nc = WW["crrt72"] == 0
    report(f"{tag} W 排除 CRRT：出入量定义", logit_or(WW[nc], "io_fo"), int(nc.sum()))
    report(f"{tag} W 排除 CRRT：体重定义", logit_or(WW[nc], "wt_fo"), int(nc.sum()))
    # 两种定义同时进入模型
    m = smf.glm(f"death ~ io_fo + wt_fo + {COV}", WW, family=sm.families.Binomial()).fit()
    for e in ("io_fo", "wt_fo"):
        b, se = m.params[e], m.bse[e]
        report(f"{tag} W 同时纳入：{e}", (np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)), len(WW))

# 连续暴露
WW = add_expo(W, 10)
print("\n== 连续暴露（每增加 5%） ==")
report("W：出入量 % 每 5%", logit_or(WW, "io_5"), len(WW))
report("W：体重变化 % 每 5%", logit_or(WW, "wt_5"), len(WW))
report("L：出入量 % 每 5%", logit_or(add_expo(d, 10), "io_5"), len(d))

# ---------------------------------------------------------------- bootstrap：OR 比值
print(f"\n== 患者 bootstrap（{N_BOOT} 次）：两种定义 OR 比值、全体 vs 被称重者 ==")
dd = add_expo(d, 10)
bs = []
for i in range(N_BOOT):
    s = dd.iloc[RNG.integers(0, len(dd), len(dd))]
    sw = s[s["weighed"]]
    try:
        o_io_w = logit_or(sw, "io_fo")[0]
        o_wt_w = logit_or(sw, "wt_fo")[0]
        o_io_l = logit_or(s, "io_fo")[0]
        w, _ = ipw(s)
        o_io_ipw = logit_or(sw, "io_fo", w.values)[0]
        o_wt_ipw = logit_or(sw, "wt_fo", w.values)[0]
        bs.append((o_io_w, o_wt_w, o_io_l, o_io_ipw, o_wt_ipw))
    except Exception:
        continue
bs = np.array(bs)
labels = ["W 出入量 OR", "W 体重 OR", "L 出入量 OR", "W+IPW 出入量 OR", "W+IPW 体重 OR"]
for j, lab in enumerate(labels):
    lo, hi = np.percentile(bs[:, j], [2.5, 97.5])
    print(f"  {lab:<18} bootstrap 95% CI {lo:.2f}–{hi:.2f}")
for name, a, b in (("OR 比值 出入量/体重（W）", 0, 1), ("OR 比值 出入量/体重（W+IPW）", 3, 4),
                   ("OR 比值 出入量 L/W", 2, 0)):
    r = bs[:, a] / bs[:, b]
    lo, hi = np.percentile(r, [2.5, 97.5])
    p = 2 * min((r <= 1).mean(), (r >= 1).mean())
    point = rows_lookup = None
    print(f"  {name:<28} 中位数 {np.median(r):.2f}，95% CI {lo:.2f}–{hi:.2f}，bootstrap p≈{p:.3f}")
    rows.append({"analysis": f"bootstrap {name}", "n": len(bs), "OR": np.median(r), "ci_low": lo, "ci_high": hi,
                 "note": f"p≈{p:.3f}"})

# ---------------------------------------------------------------- 第二层预览：谁被称重
print("\n== 第二层预览：第 3 天是否被称重的决定因素（L 中，校正 OR） ==")
_, wm = ipw(dd)
for v in ("io_pct", "age", "sofa_d1", "vent72", "vaso72", "crrt72", "loop72", "surgical", "sepsis3", "bmi"):
    b, se = wm.params[v], wm.bse[v]
    print(f"  {v:<12} OR {np.exp(b):.2f} ({np.exp(b - 1.96 * se):.2f}–{np.exp(b + 1.96 * se):.2f})")
    rows.append({"analysis": f"被称重决定因素：{v}", "n": len(dd), "OR": np.exp(b),
                 "ci_low": np.exp(b - 1.96 * se), "ci_high": np.exp(b + 1.96 * se), "note": "layer2 preview"})
for u, coef in wm.params.items():
    if u.startswith("C(unit)"):
        print(f"  {u:<60} OR {np.exp(coef):.2f}")

# ---------------------------------------------------------------- Cox（landmark → 入科后 28 天）
print("\n== Cox 模型（W，landmark 至入科后 28 天） ==")
WW = add_expo(W, 10)
horizon = 25.0  # 入科后 28 天 − landmark 3 天
t = (pd.to_datetime(WW["death_time"]) - pd.to_datetime(WW["lm_time"])).dt.total_seconds() / 86400
WW["T"] = t.where(t.notna() & (t <= horizon), horizon).clip(lower=0.01)
WW["E"] = (t.notna() & (t <= horizon)).astype(int)
cox_cov = ["age", "male", "sofa_d1", "charlson", "sepsis3", "vent72", "vaso72", "crrt72", "loop72", "surgical",
           "lactate_max", "lactate_max_miss", "creatinine_max", "albumin_min", "albumin_min_miss", "bmi", "bmi_miss"]
units = pd.get_dummies(WW["unit"], prefix="u", drop_first=True, dtype=int)
for e in ("io_fo", "wt_fo"):
    X = pd.concat([WW[["T", "E", e] + cox_cov], units], axis=1)
    cph = CoxPHFitter(penalizer=0.001).fit(X, "T", "E")
    s = cph.summary.loc[e]
    report(f"Cox W：{e}", (s["exp(coef)"], s["exp(coef) lower 95%"], s["exp(coef) upper 95%"]), len(WW), "HR")

pd.DataFrame(rows).to_csv(os.path.join(OUT, "layer3_landmark.csv"), index=False, encoding="utf-8-sig")
print("\n结果已写入", os.path.join(OUT, "layer3_landmark.csv"))
