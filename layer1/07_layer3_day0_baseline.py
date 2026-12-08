"""第三层敏感性分析：以第 0 天首次实测体重为基线，避免入科体重（常为估计值）的误差。

人群：landmark 人群中第 0 天和第 3 天都有每日体重的患者。
暴露（同一时间窗：第 0 天称重 → 第 3 天称重）：
  wt0_pct：体重变化 / 第 0 天体重
  io0_pct：同一窗口内净液体平衡 / 第 0 天体重
另给出主分析定义（入科体重基线、0–72h 出入量）在同一批患者中的结果，便于比较。
"""
import os
import warnings

import numpy as np
import pandas as pd
import psycopg2
import statsmodels.api as sm
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
RNG = np.random.default_rng(20261109)
conn = psycopg2.connect(dbname="mimiciv31")

d = pd.read_sql("""
SELECT l.*, w0.wt_kg AS wt0, io.net_ml AS net0_ml, io.no_input_rows AS no_in0, io.no_output_rows AS no_out0
FROM fluidf.lm_cov l
JOIN fluidf.wt_events w0 ON w0.stay_id = l.stay_id AND w0.icu_day = 0
JOIN fluidf.win2_io io ON io.wtype = 'cum0_d3' AND io.wid = l.stay_id
WHERE l.wt_d3 IS NOT NULL
""", conn)
d = d[~(d["no_input72"] | d["no_output72"] | d["no_in0"] | d["no_out0"])].copy()
d["wt0_pct"] = 100 * (d["wt_d3"] - d["wt0"]) / d["wt0"]
d["io0_pct"] = 100 * d["net0_ml"] / (d["wt0"] * 1000)
d["wt_pct"] = 100 * (d["wt_d3"] - d["adm_wt_kg"]) / d["adm_wt_kg"]
d["io_pct"] = 100 * d["net72_ml"] / (d["adm_wt_kg"] * 1000)
d = d[(d["wt0_pct"].abs() <= 25) & (d["wt_pct"].abs() <= 25)]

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

print(f"第 0 天与第 3 天均有体重的 landmark 患者：{len(d):,} 人，28 天死亡率 {100 * d['death'].mean():.1f}%")
print(f"第 0 天称重 → 第 3 天称重：体重变化中位数 {d['wt0_pct'].median():+.1f}%，净平衡中位数 {d['io0_pct'].median():+.1f}%；"
      f"两者相关 r = {np.corrcoef(d['wt0_pct'], d['io0_pct'])[0, 1]:.2f}")
print(f"（入科体重基线：体重变化 vs 0–72h 平衡 r = {np.corrcoef(d['wt_pct'], d['io_pct'])[0, 1]:.2f}）")


def fit(df, expo):
    m = smf.glm(f"death ~ {expo} + {COV}", df, family=sm.families.Binomial()).fit()
    return m.params[expo], m.bse[expo]


rows = []
specs = [("第0天基线：体重变化 每 5%", "wt0_pct"), ("第0天基线：同窗口净平衡 每 5%", "io0_pct"),
         ("入科体重基线：体重变化 每 5%（同一批患者）", "wt_pct"), ("入科体重基线：0–72h 净平衡 每 5%（同一批患者）", "io_pct")]
for label, v in specs:
    df = d.assign(x=d[v] / 5)
    b, se = fit(df, "x")
    rows.append({"analysis": label, "n": len(df), "OR": np.exp(b), "ci_low": np.exp(b - 1.96 * se),
                 "ci_high": np.exp(b + 1.96 * se)})
    print(f"{label:<44} OR {np.exp(b):.2f} ({np.exp(b - 1.96 * se):.2f}–{np.exp(b + 1.96 * se):.2f})")

for thr in (5, 10):
    for label, v in (("第0天基线 体重定义", "wt0_pct"), ("第0天基线 出入量定义", "io0_pct")):
        df = d.assign(x=(d[v] >= thr).astype(int))
        b, se = fit(df, "x")
        rows.append({"analysis": f"{label} ≥{thr}%", "n": len(df), "OR": np.exp(b), "ci_low": np.exp(b - 1.96 * se),
                     "ci_high": np.exp(b + 1.96 * se), "exposed_pct": 100 * df["x"].mean()})
        print(f"{label} ≥{thr}%（暴露 {100 * df['x'].mean():.1f}%）  OR {np.exp(b):.2f} "
              f"({np.exp(b - 1.96 * se):.2f}–{np.exp(b + 1.96 * se):.2f})")

# 连续暴露 OR 比值（出入量 / 体重，第0天基线）的 bootstrap
r = []
for _ in range(300):
    s = d.iloc[RNG.integers(0, len(d), len(d))]
    r.append(np.exp(fit(s.assign(x=s["io0_pct"] / 5), "x")[0] - fit(s.assign(x=s["wt0_pct"] / 5), "x")[0]))
r = np.array(r)
lo, hi = np.percentile(r, [2.5, 97.5])
p = 2 * min((r <= 1).mean(), (r >= 1).mean())
print(f"OR 比值（每 5%，出入量/体重，第0天基线）：中位数 {np.median(r):.2f}，95% CI {lo:.2f}–{hi:.2f}，p≈{p:.3f}")
rows.append({"analysis": "bootstrap OR 比值 出入量/体重（第0天基线，每5%）", "n": len(d), "OR": np.median(r),
             "ci_low": lo, "ci_high": hi, "note": f"p≈{p:.3f}"})
pd.DataFrame(rows).to_csv(os.path.join(OUT, "layer3_day0_baseline.csv"), index=False, encoding="utf-8-sig")
