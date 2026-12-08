"""方向F：基线体重时间点敏感性分析，MIMIC-IV 与 eICU 同一口径。

在验证子样本（第 0 天与第 3 天均被称重、W0 不早于 A、72 h 出入量完整）中：
  1. 体重定义三种基线：入院体重 A；第 0 天首次实测体重 W0；W0 − (A→W0 期间净平衡)
  2. A 与 W0 记录间隔 ≤ 2 h 的亚组：A 与 W0 两种基线
  3. 72 h 出入量拆分：A→W0（早期）与 W0→72 h（后期），分别及同时纳入
  4. |A − W0| > 5 kg 比例：原始与扣除期间净平衡后，按间隔分层
eICU：admissionweight 无记录时刻，视为入科时（offset 0）；模型加医院固定效应并按医院聚类 SE。
依赖：MIMIC fluidf.aw_w0_io（02_fluid_between_weights.sql），eICU fluidf.aw_w0_io（05_eicu_fluid_between_weights.sql）。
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


def connect(db):
    return psycopg2.connect(dbname=db)


def load(db):
    if db == "mimic":
        d = pd.read_sql("""
            SELECT l.*, w0.wt_kg AS wt0, f.net_ml AS net_a_w0_ml, f.gap_h
            FROM fluidf.lm_cov l
            LEFT JOIN fluidf.wt_events w0 ON w0.stay_id = l.stay_id AND w0.icu_day = 0
            LEFT JOIN fluidf.aw_w0_io f ON f.stay_id = l.stay_id""", connect("mimiciv31"))
        d["male"] = (d["gender"] == "M").astype(int)
        d["sev"], d["sepsis"], d["unit_raw"], d["hosp"] = d["sofa_d1"], d["sepsis3"], d["first_careunit"], "1"
        cov = ("age + male + sev + charlson + sepsis + vent72 + vaso72 + crrt72 + loop72 + surgical + C(unit)"
               " + lactate_max + lactate_max_miss + creatinine_max + albumin_min + albumin_min_miss + bmi + bmi_miss")
        extra, n_units, cluster = ["charlson"], 6, False
    else:
        d = pd.read_sql("""
            SELECT l.*, f.net_ml AS net_a_w0_ml, f.gap_h
            FROM fluidf.lm_cov l
            LEFT JOIN fluidf.aw_w0_io f ON f.patientunitstayid = l.patientunitstayid""", connect("eicu"))
        d["male"] = (d["gender"] == "Male").astype(int)
        d["sev"], d["unit_raw"], d["hosp"] = d["apache"], d["unittype"], d["hospitalid"].astype(str)
        cov = ("age + male + sev + sev_miss + sepsis + vent72 + vaso72 + crrt72 + loop72 + surgical + C(unit)"
               " + lactate_max + lactate_max_miss + creatinine_max + albumin_min + albumin_min_miss + bmi + bmi_miss"
               " + C(hosp)")
        extra, n_units, cluster = [], 5, True
    d = d[~(d["no_input72"].fillna(True) | d["no_output72"].fillna(True))].copy()
    d["death"] = d["death_28d"].astype(int)
    for b in ("sepsis", "vent72", "vaso72", "crrt72", "loop72", "surgical"):
        d[b] = d[b].fillna(False).astype(int)
    top = d["unit_raw"].value_counts().index[:n_units]
    d["unit"] = np.where(d["unit_raw"].isin(top), d["unit_raw"], "Other")
    for c in ["sev", "lactate_max", "creatinine_max", "albumin_min", "bmi", "age"] + extra:
        d[c + "_miss"] = d[c].isna().astype(int)
        d[c] = d[c].fillna(d[c].median())
    d["lactate_max"] = d["lactate_max"].clip(upper=15)
    d["creatinine_max"] = d["creatinine_max"].clip(upper=10)
    d["bmi"] = d["bmi"].clip(15, 60)
    A = d["adm_wt_kg"]
    d["X_A"] = 100 * (d["wt_d3"] - A) / A
    d["X_T"] = 100 * (d["wt_d3"] - d["wt0"]) / d["wt0"]
    d["wt0_adj"] = d["wt0"] - d["net_a_w0_ml"] / 1000
    d["X_Tadj"] = 100 * (d["wt_d3"] - d["wt0_adj"]) / d["wt0_adj"]
    d["B_all"] = 100 * d["net72_ml"] / (A * 1000)
    d["B_early"] = 100 * d["net_a_w0_ml"] / (A * 1000)
    d["B_late"] = d["B_all"] - d["B_early"]
    W = d[d["wt_d3"].notna() & (d["X_A"].abs() <= 25)]
    v = W[W["wt0"].notna() & (W["X_T"].abs() <= 25) & W["net_a_w0_ml"].notna()
          & (W["X_Tadj"].abs() <= 25) & (W["gap_h"] >= 0)].copy()
    return d, v, cov, cluster


def fit(df, terms, cov, cluster):
    df = df.copy()
    for t in terms:
        df[t + "_5"] = df[t] / 5
    m = smf.glm(f"death ~ {' + '.join(t + '_5' for t in terms)} + {cov}", df, family=sm.families.Binomial())
    r = m.fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(df["hosp"])[0]}) if cluster else m.fit()
    out = []
    for t in terms:
        b, se = r.params[t + "_5"], r.bse[t + "_5"]
        out.append((t, np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)))
    return out


rows, desc = [], []
for db, lab in (("mimic", "MIMIC-IV"), ("eicu", "eICU")):
    d, v, cov, cluster = load(db)
    close = v[v["gap_h"] <= 2]
    specs = [("validation", v, ["X_A"]), ("validation", v, ["X_T"]), ("validation", v, ["X_Tadj"]),
             ("gap <= 2 h", close, ["X_A"]), ("gap <= 2 h", close, ["X_T"]),
             ("validation", v, ["B_all"]), ("validation", v, ["B_early"]), ("validation", v, ["B_late"]),
             ("validation, joint", v, ["B_early", "B_late"])]
    for pop, df, terms in specs:
        for t, o, lo, hi in fit(df, terms, cov, cluster):
            rows.append({"db": lab, "population": pop, "exposure": t, "n": len(df), "deaths": int(df["death"].sum()),
                         "mean_exposure": df[t].mean(), "OR": o, "lo": lo, "hi": hi})
    # |A − W0| > 5 kg：原始与扣除期间净平衡，按间隔分层（不限第 3 天称重）
    e = d[d["wt0"].notna() & d["net_a_w0_ml"].notna() & (d["gap_h"] >= 0)].copy()
    e["diff_raw"] = e["adm_wt_kg"] - e["wt0"]
    e["diff_adj"] = e["adm_wt_kg"] - e["wt0_adj"]
    e["gap_bin"] = pd.cut(e["gap_h"], [-0.01, 2, 6, 12, 24, 1e9], labels=["0-2", "2-6", "6-12", "12-24", ">24"])
    for g, x in list(e.groupby("gap_bin", observed=True)) + [("all", e)]:
        desc.append({"db": lab, "gap_h": g, "n": len(x), "pct_gt5_raw": 100 * (x["diff_raw"].abs() > 5).mean(),
                     "pct_gt5_adj": 100 * (x["diff_adj"].abs() > 5).mean(), "mean_net_L": x["net_a_w0_ml"].mean() / 1000,
                     "mean_diff_raw": x["diff_raw"].mean(), "mean_diff_adj": x["diff_adj"].mean()})
    print(lab, "validation n =", len(v), "deaths =", int(v["death"].sum()), "median gap h =", round(v["gap_h"].median(), 1),
          "mean early net L =", round(v["net_a_w0_ml"].mean() / 1000, 2))

res, desc = pd.DataFrame(rows), pd.DataFrame(desc)
pd.set_option("display.width", 200)
print(res.round(3).to_string(index=False))
print(desc.round(2).to_string(index=False))
res.to_csv(os.path.join(OUT, "baseline_timing_both.csv"), index=False, encoding="utf-8-sig")
desc.to_csv(os.path.join(OUT, "baseline_timing_gap_desc.csv"), index=False, encoding="utf-8-sig")
