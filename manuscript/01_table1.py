"""Table 1：两库 72h landmark 人群（出入量完整），按第 3 天是否被称重分组的基线特征与标准化均数差（SMD）。
同时输出流程图所需的各步人数。"""
import os
import warnings

import numpy as np
import pandas as pd
import psycopg2

warnings.filterwarnings("ignore")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)


def conn(db):
    return psycopg2.connect(dbname=db)


def prep(d, db):
    n_lm = len(d)
    d = d[~(d["no_input72"].fillna(True) | d["no_output72"].fillna(True))].copy()
    d["wt_pct"] = 100 * (d["wt_d3"] - d["adm_wt_kg"]) / d["adm_wt_kg"]
    d["weighed"] = d["wt_d3"].notna() & (d["wt_pct"].abs() <= 25)
    d["io_pct"] = 100 * d["net72_ml"] / (d["adm_wt_kg"] * 1000)
    d["net72_l"] = d["net72_ml"] / 1000
    d["db"] = db
    return d, n_lm


m = pd.read_sql("SELECT * FROM fluidf.lm_cov", conn("mimiciv31"))
m["male"] = m["gender"] == "M"
m["sev"] = m["sofa_d1"]
m["sepsis"] = m["sepsis3"]
m["unit"] = m["first_careunit"]
m, n_lm_m = prep(m, "MIMIC-IV")

e = pd.read_sql("SELECT * FROM fluidf.lm_cov", conn("eicu"))
e["male"] = e["gender"] == "Male"
e["sev"] = e["apache"]
e["unit"] = e["unittype"]
e, n_lm_e = prep(e, "eICU")


def med_iqr(x):
    x = x.dropna()
    return f"{x.median():.1f} ({x.quantile(.25):.1f}–{x.quantile(.75):.1f})"


def n_pct(x):
    x = x.fillna(False).astype(bool)
    return f"{x.sum():,} ({100 * x.mean():.1f})"


def smd_cont(a, b):
    a, b = a.dropna(), b.dropna()
    return abs(a.mean() - b.mean()) / np.sqrt((a.var() + b.var()) / 2)


def smd_bin(a, b):
    p1, p2 = a.fillna(False).astype(float).mean(), b.fillna(False).astype(float).mean()
    return abs(p1 - p2) / np.sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / 2)


rows_cont = [("Age, years", "age"), ("Severity: SOFA day 1 (MIMIC-IV) / APACHE IVa (eICU)", "sev"),
             ("Admission weight, kg", "adm_wt_kg"), ("BMI, kg/m²", "bmi"),
             ("Net balance 0–72 h, L", "net72_l"), ("Net balance 0–72 h, % of admission weight", "io_pct"),
             ("Lactate day 1 max, mmol/L", "lactate_max"), ("Creatinine day 1 max, mg/dL", "creatinine_max")]
rows_bin = [("Male", "male"), ("Sepsis", "sepsis"), ("Surgical admission", "surgical"),
            ("Invasive ventilation before 72 h", "vent72"), ("Vasopressor before 72 h", "vaso72"),
            ("CRRT / dialysis before 72 h", "crrt72"), ("Loop diuretic before 72 h", "loop72"),
            ("28-day mortality", "death_28d")]

out = []
for d in (m, e):
    db = d["db"].iloc[0]
    w, nw = d[d["weighed"]], d[~d["weighed"]]
    out.append({"db": db, "variable": "N", "all": f"{len(d):,}", "weighed": f"{len(w):,}", "not_weighed": f"{len(nw):,}", "smd": ""})
    for lab, v in rows_cont:
        out.append({"db": db, "variable": lab, "all": med_iqr(d[v]), "weighed": med_iqr(w[v]),
                    "not_weighed": med_iqr(nw[v]), "smd": f"{smd_cont(w[v], nw[v]):.2f}"})
    for lab, v in rows_bin:
        out.append({"db": db, "variable": lab + ", n (%)", "all": n_pct(d[v]), "weighed": n_pct(w[v]),
                    "not_weighed": n_pct(nw[v]), "smd": f"{smd_bin(w[v], nw[v]):.2f}"})
    if db == "MIMIC-IV":
        out.append({"db": db, "variable": "Charlson index", "all": med_iqr(d["charlson"]), "weighed": med_iqr(w["charlson"]),
                    "not_weighed": med_iqr(nw["charlson"]), "smd": f"{smd_cont(w['charlson'], nw['charlson']):.2f}"})
    for u, c in d["unit"].value_counts().head(5).items():
        out.append({"db": db, "variable": f"ICU type: {u}, n (%)", "all": n_pct(d["unit"] == u),
                    "weighed": n_pct(w["unit"] == u), "not_weighed": n_pct(nw["unit"] == u),
                    "smd": f"{smd_bin(w['unit'] == u, nw['unit'] == u):.2f}"})

t1 = pd.DataFrame(out)
t1.to_csv(os.path.join(OUT, "table1.csv"), index=False, encoding="utf-8-sig")
print(t1.to_string(index=False))

# 流程图人数
flow = {
    "MIMIC landmark (alive, in ICU at 72h, valid admission weight)": n_lm_m,
    "MIMIC complete 0-72h I/O": len(m), "MIMIC weighed day 3": int(m["weighed"].sum()),
    "eICU landmark": n_lm_e, "eICU complete 0-72h I/O": len(e), "eICU weighed day 3": int(e["weighed"].sum()),
}
for q, db in (("SELECT COUNT(*) FROM mimiciv_icu.icustays", "MIMIC ICU stays"),
              ("SELECT COUNT(DISTINCT subject_id) FROM mimiciv_icu.icustays", "MIMIC patients"),
              ("SELECT COUNT(*) FROM fluidf.cohort", "MIMIC first stay >=48h adult")):
    flow[db] = pd.read_sql(q, conn("mimiciv31")).iloc[0, 0]
for q, db in (("SELECT COUNT(*) FROM public.patient", "eICU ICU stays"),
              ("SELECT COUNT(DISTINCT uniquepid) FROM public.patient", "eICU patients"),
              ("SELECT COUNT(*) FROM fluidf.cohort_all", "eICU first stay >=48h"),
              ("SELECT COUNT(*) FROM fluidf.cohort_all WHERE age >= 18", "eICU first stay >=48h adult"),
              ("SELECT COUNT(*) FROM fluidf.cohort", "eICU complete-hospital cohort")):
    flow[db] = pd.read_sql(q, conn("eicu")).iloc[0, 0]
pd.Series(flow).to_csv(os.path.join(OUT, "flow_counts.csv"), header=["n"], encoding="utf-8-sig")
print(pd.Series(flow).to_string())
