"""敏感性分析：参照基线扣除入院体重记录时刻到第 0 天称重之间的净液体平衡。

质疑：第 0 天实测体重 W0 是入科数小时后测的，已包含复苏液体；以 W0 为基线的"参照"暴露
其实衡量的是复苏后的体重增加，而不是校正了入院体重误差。
做法（MIMIC-IV，与 01_error_correction.py 相同的人群和协变量）：
  W0_adj = W0 − 净平衡(A 时刻 → W0 时刻)，即回推到入院体重记录时刻的"补液前"体重
  X_Tadj = 100 × (第 3 天体重 − W0_adj) / W0_adj
若 X_Tadj 的 OR 仍与 X_T 相近，则结论不能用"W0 已含复苏液体"解释。
另做：只保留 A 与 W0 记录间隔 ≤ 2 h 的患者（几乎无补液）。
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
conn = psycopg2.connect(dbname="mimiciv31")

d = pd.read_sql("""
SELECT l.*, w0.wt_kg AS wt0, f.net_ml AS net_a_w0_ml, f.gap_h AS gap_a_w0_h
FROM fluidf.lm_cov l
LEFT JOIN fluidf.wt_events w0 ON w0.stay_id = l.stay_id AND w0.icu_day = 0
LEFT JOIN fluidf.aw_w0_io f ON f.stay_id = l.stay_id
""", conn)
d = d[~(d["no_input72"].fillna(True) | d["no_output72"].fillna(True))].copy()
d["death"] = d["death_28d"].astype(int)
d["male"] = (d["gender"] == "M").astype(int)
d["sev"] = d["sofa_d1"]
d["sepsis"] = d["sepsis3"]
for b in ("sepsis", "vent72", "vaso72", "crrt72", "loop72", "surgical"):
    d[b] = d[b].fillna(False).astype(int)
top = d["first_careunit"].value_counts().index[:6]
d["unit"] = np.where(d["first_careunit"].isin(top), d["first_careunit"], "Other")
for c in ("sev", "lactate_max", "creatinine_max", "albumin_min", "bmi", "age", "charlson"):
    d[c + "_miss"] = d[c].isna().astype(int)
    d[c] = d[c].fillna(d[c].median())
d["lactate_max"] = d["lactate_max"].clip(upper=15)
d["creatinine_max"] = d["creatinine_max"].clip(upper=10)
d["bmi"] = d["bmi"].clip(15, 60)
COV = ("age + male + sev + charlson + sepsis + vent72 + vaso72 + crrt72 + loop72 + surgical + C(unit)"
       " + lactate_max + lactate_max_miss + creatinine_max + albumin_min + albumin_min_miss + bmi + bmi_miss")

A = d["adm_wt_kg"]
d["X_A"] = 100 * (d["wt_d3"] - A) / A
d["X_T"] = 100 * (d["wt_d3"] - d["wt0"]) / d["wt0"]
d["wt0_adj"] = d["wt0"] - d["net_a_w0_ml"].fillna(0) / 1000
d["X_Tadj"] = 100 * (d["wt_d3"] - d["wt0_adj"]) / d["wt0_adj"]
W = d[d["wt_d3"].notna() & (d["X_A"].abs() <= 25)]
v = W[W["wt0"].notna() & (W["X_T"].abs() <= 25) & W["net_a_w0_ml"].notna() & (W["X_Tadj"].abs() <= 25)]


def fit(df, x):
    m = smf.glm(f"death ~ x + {COV}", df.assign(x=x / 5), family=sm.families.Binomial()).fit()
    b, se = m.params["x"], m.bse["x"]
    return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)


rows = []
for lab, df, col in (("Admission-weight baseline (naive)", v, "X_A"),
                     ("Day-0 measured weight baseline", v, "X_T"),
                     ("Day-0 weight minus fluid given since admission weight", v, "X_Tadj")):
    o = fit(df, df[col])
    rows.append({"population": "validation subsample (W0 after A, fluid data available)", "baseline": lab,
                 "n": len(df), "deaths": int(df["death"].sum()), "OR": o[0], "lo": o[1], "hi": o[2]})
close = v[v["gap_a_w0_h"] <= 2]
for lab, col in (("Admission-weight baseline (naive)", "X_A"), ("Day-0 measured weight baseline", "X_T")):
    o = fit(close, close[col])
    rows.append({"population": "A and W0 charted ≤ 2 h apart", "baseline": lab,
                 "n": len(close), "deaths": int(close["death"].sum()), "OR": o[0], "lo": o[1], "hi": o[2]})
res = pd.DataFrame(rows)
print(res.round(3).to_string(index=False))
res.to_csv(os.path.join(OUT, "fluid_adjusted_reference.csv"), index=False, encoding="utf-8-sig")
