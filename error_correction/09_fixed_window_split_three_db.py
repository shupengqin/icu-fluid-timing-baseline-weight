"""方向F：72 h 出入量按入科后固定时间（6 h / 12 h）切分为早期与后期，三库同一口径。

SICdb 没有重复实测体重，无法按"首次称重"切分；此处用固定切点检验同一假设：
早期（复苏期）净入量与后期累积对 28 天死亡的关联方向是否相反。
人群：各库 72 h landmark 队列中出入量完整者（不要求被称重）；暴露 = 净出入量占入科体重百分比，按每 5% 报告 OR。
依赖：MIMIC fluidf.lm_early_io（07_*.sql）、eICU fluidf.lm_early_io（08_*.sql）、SICdb fluidf.lm_cov（sicdb/02_*.sql）。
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
    if db == "MIMIC-IV":
        d = pd.read_sql("""
            SELECT l.*, e6.net_ml AS net6_ml, e12.net_ml AS net12_ml
            FROM fluidf.lm_cov l
            LEFT JOIN fluidf.lm_early_io e6  ON e6.stay_id = l.stay_id AND e6.wtype = 'e6'
            LEFT JOIN fluidf.lm_early_io e12 ON e12.stay_id = l.stay_id AND e12.wtype = 'e12'""", connect("mimiciv31"))
        d["male"] = (d["gender"] == "M").astype(int)
        d["sev"], d["sepsis"], d["unit_raw"], d["hosp"] = d["sofa_d1"], d["sepsis3"], d["first_careunit"], "1"
        cov = ("age + male + sev + charlson + sepsis + vent72 + vaso72 + crrt72 + loop72 + surgical + C(unit)"
               " + lactate_max + lactate_max_miss + creatinine_max + albumin_min + albumin_min_miss + bmi + bmi_miss")
        extra, n_units, cluster = ["charlson"], 6, False
    elif db == "eICU":
        d = pd.read_sql("""
            SELECT l.*, e6.net_ml AS net6_ml, e12.net_ml AS net12_ml
            FROM fluidf.lm_cov l
            LEFT JOIN fluidf.lm_early_io e6  ON e6.patientunitstayid = l.patientunitstayid AND e6.wtype = 'e6'
            LEFT JOIN fluidf.lm_early_io e12 ON e12.patientunitstayid = l.patientunitstayid AND e12.wtype = 'e12'""",
                        connect("eicu"))
        d["male"] = (d["gender"] == "Male").astype(int)
        d["sev"], d["unit_raw"], d["hosp"] = d["apache"], d["unittype"], d["hospitalid"].astype(str)
        cov = ("age + male + sev + sev_miss + sepsis + vent72 + vaso72 + crrt72 + loop72 + surgical + C(unit)"
               " + lactate_max + lactate_max_miss + creatinine_max + albumin_min + albumin_min_miss + bmi + bmi_miss"
               " + C(hosp)")
        extra, n_units, cluster = [], 5, True
    else:
        d = pd.read_sql("SELECT * FROM fluidf.lm_cov", connect("sicdb"))
        d["male"] = d["male"].astype(int)
        d["sev"], d["unit_raw"], d["hosp"] = d["saps3"], d["hospitalunit"].astype(str), "1"
        cov = ("age + male + sev + sepsis + vent72 + vaso72 + crrt72 + loop72 + surgical + C(unit)"
               " + lactate_max + lactate_max_miss + creatinine_max + albumin_min + albumin_min_miss + bmi + bmi_miss")
        extra, n_units, cluster = [], 4, False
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
    A = d["adm_wt_kg"] * 1000
    d["B_all"] = 100 * d["net72_ml"] / A
    for h in (6, 12):
        d[f"B_early{h}"] = 100 * d[f"net{h}_ml"] / A
        d[f"B_late{h}"] = d["B_all"] - d[f"B_early{h}"]
    # 极端值：总平衡绝对值 > 25% 体重视为不可信（与体重定义的清洗阈值一致）
    d = d[(d["B_all"].abs() <= 25) & d["net12_ml"].notna()]
    return d, cov, cluster


def fit(df, terms, cov, cluster):
    df = df.copy()
    for t in terms:
        df[t + "_5"] = df[t] / 5
    m = smf.glm(f"death ~ {' + '.join(t + '_5' for t in terms)} + {cov}", df, family=sm.families.Binomial())
    r = m.fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(df["hosp"])[0]}) if cluster else m.fit()
    return [(t, *np.exp([r.params[t + "_5"], r.params[t + "_5"] - 1.96 * r.bse[t + "_5"],
                         r.params[t + "_5"] + 1.96 * r.bse[t + "_5"]])) for t in terms]


rows = []
for db in ("MIMIC-IV", "eICU", "SICdb"):
    d, cov, cluster = load(db)
    specs = [("separate", ["B_all"])]
    for h in (6, 12):
        specs += [("separate", [f"B_early{h}"]), ("separate", [f"B_late{h}"]), ("joint", [f"B_early{h}", f"B_late{h}"])]
    for model, terms in specs:
        for t, o, lo, hi in fit(d, terms, cov, cluster):
            rows.append({"db": db, "model": model, "exposure": t, "n": len(d), "deaths": int(d["death"].sum()),
                         "mean_pct": d[t].mean(), "mean_L": None, "OR": o, "lo": lo, "hi": hi})
    print(f"{db}: n = {len(d)}, deaths = {int(d['death'].sum())}, mean net 0–12 h = {d['net12_ml'].mean() / 1000:.2f} L, "
          f"0–72 h = {d['net72_ml'].mean() / 1000:.2f} L")
res = pd.DataFrame(rows).drop(columns="mean_L")
pd.set_option("display.width", 200)
print(res.round(3).to_string(index=False))
res.to_csv(os.path.join(OUT, "fixed_window_split_three_db.csv"), index=False, encoding="utf-8-sig")
