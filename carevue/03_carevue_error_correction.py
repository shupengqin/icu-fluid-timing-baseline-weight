"""MIMIC-III CareVue 外部验证：入院体重误差校正（与 error_correction/01_error_correction.py 同一方法）。

CareVue 中入院体重 A 与第 0 天每日体重 W0 几乎同时记录（间隔中位数 0.17 h），
A − W0 不含入科后补液，是"纯"测量误差。若在此条件下仍看到
  naive（A 基线）体重定义 OR ≈ 1，而参照（W0 基线）与回归校准后 OR > 1，
则主分析的结论不能用"W0 已包含复苏液体"来解释。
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
RNG = np.random.default_rng(20261208)
N_BOOT = 500

d = pd.read_sql("SELECT * FROM fluidf.cv_lm",
                psycopg2.connect(dbname="mimiciii"))
d = d[~(d["no_input"] | d["no_output"])].copy()
d["death"] = d["death_28d"].astype(int)
d["male"] = (d["gender"] == "M").astype(int)
for b in ("sepsis", "vent72", "vaso72", "crrt72"):
    d[b] = d[b].fillna(False).astype(int)
top = d["first_careunit"].value_counts().index[:4]
d["unit"] = np.where(d["first_careunit"].isin(top), d["first_careunit"], "Other")
h = d["height"].where(d["height"].between(120, 220))
d["bmi"] = d["adm_wt"] / (h / 100) ** 2
for c in ("sofa", "elix", "lactate_max", "creatinine_max", "albumin_min", "bmi"):
    d[c + "_miss"] = d[c].isna().astype(int)
    d[c] = d[c].fillna(d[c].median())
d["lactate_max"] = d["lactate_max"].clip(upper=15)
d["creatinine_max"] = d["creatinine_max"].clip(upper=10)
d["bmi"] = d["bmi"].clip(15, 60)
COV = ("age + male + sofa + elix + sepsis + vent72 + vaso72 + crrt72 + C(unit)"
       " + lactate_max + lactate_max_miss + creatinine_max + albumin_min + albumin_min_miss + bmi + bmi_miss")

A = d["adm_wt"]
d["X_A"] = 100 * (d["wt_d3"] - A) / A
d["IO_A"] = 100 * d["net72_ml"] / (A * 1000)
d["X_T"] = 100 * (d["wt_d3"] - d["wt0"]) / d["wt0"]
d["IO_T"] = 100 * d["net72_ml"] / (d["wt0"] * 1000)
W = d[d["wt_d3"].notna() & (d["X_A"].abs() <= 25)].copy().reset_index(drop=True)
W["valid"] = W["wt0"].notna() & (W["X_T"].abs() <= 25)
v = W[W["valid"]]
print(f"landmark（出入量完整）{len(d):,}；第 3 天被称重 W = {len(W):,}（死亡 {W['death'].sum()}）；"
      f"验证子样本 {len(v):,}（死亡 {v['death'].sum()}）")

e = v["adm_wt"] - v["wt0"]
print(f"A − W0：均值 {e.mean():+.2f} kg，SD {e.std():.2f}，完全相同 {100 * (e.abs() < 0.05).mean():.1f}%，"
      f"|差|>5 kg {100 * (e.abs() > 5).mean():.1f}%；记录间隔中位数 {v['gap_h'].median():.2f} h；"
      f"|误差| 死亡 {e[v['death'] == 1].abs().mean():.2f} vs 存活 {e[v['death'] == 0].abs().mean():.2f} kg")


def fit(df, x):
    m = smf.glm(f"death ~ x + {COV}", df.assign(x=x), family=sm.families.Binomial()).fit()
    return m.params["x"], m.bse["x"]


b, se = fit(v, e.abs() / 5)
print(f"校正后每 5 kg |误差| 的死亡 OR {np.exp(b):.2f}（{np.exp(b - 1.96 * se):.2f}–{np.exp(b + 1.96 * se):.2f}）")
rows = [{"analysis": "|A−W0| per 5 kg, death OR", "n": len(v), "OR": np.exp(b),
         "lo": np.exp(b - 1.96 * se), "hi": np.exp(b + 1.96 * se)}]


def calib(df, target):
    vv = df[df["valid"]]
    cal = smf.ols(f"{target} ~ X_A + IO_A + {COV}", vv).fit()
    p = cal.predict(df)
    p[df["valid"]] = df.loc[df["valid"], target]
    return p, cal


for naive, target, name in (("X_A", "X_T", "weight change"), ("IO_A", "IO_T", "charted balance")):
    for lab, df, x in ((f"{name}: naive, all W", W, W[naive]), (f"{name}: naive, validation", v, v[naive]),
                       (f"{name}: reference (W0), validation", v, v[target])):
        b, se = fit(df, x / 5)
        rows.append({"analysis": lab, "n": len(df), "OR": np.exp(b), "lo": np.exp(b - 1.96 * se), "hi": np.exp(b + 1.96 * se)})
    p, cal = calib(W, target)
    b, _ = fit(W, p / 5)
    bs = []
    for _ in range(N_BOOT):
        s = W.iloc[RNG.integers(0, len(W), len(W))].reset_index(drop=True)
        try:
            pp, _ = calib(s, target)
            bs.append(fit(s, pp / 5)[0])
        except Exception:
            continue
    lo, hi = np.percentile(bs, [2.5, 97.5])
    rows.append({"analysis": f"{name}: regression calibration, all W", "n": len(W), "OR": np.exp(b),
                 "lo": np.exp(lo), "hi": np.exp(hi), "note": f"R2 {cal.rsquared:.2f}; X_A coef {cal.params['X_A']:.2f}"})

res = pd.DataFrame(rows)
print(res.round(3).to_string(index=False))
res.to_csv(os.path.join(OUT, "carevue_error_correction.csv"), index=False, encoding="utf-8-sig")
