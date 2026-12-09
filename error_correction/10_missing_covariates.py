"""Missing values per covariate in the landmark analysis populations (RECORD/STROBE item 14b).

Population = the one used for the fixed-time split models (09_fixed_window_split_three_db.py):
72-h landmark patients with complete intake/output and |0-72 h balance| <= 25% of admission weight.
Counts are taken before any imputation. Counts of 1-9 are shown as "<10".
"""
import os

import numpy as np
import pandas as pd
import psycopg2

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)


def connect(db):
    return psycopg2.connect(dbname=db)


def load(db):
    if db == "MIMIC-IV":
        d = pd.read_sql("""
            SELECT l.*, e12.net_ml AS net12_ml
            FROM fluidf.lm_cov l
            LEFT JOIN fluidf.lm_early_io e12 ON e12.stay_id = l.stay_id AND e12.wtype = 'e12'""", connect("mimiciv31"))
        d["sex"], d["sev"], d["sepsis"], d["unit_raw"] = d["gender"], d["sofa_d1"], d["sepsis3"], d["first_careunit"]
    elif db == "eICU":
        d = pd.read_sql("""
            SELECT l.*, e12.net_ml AS net12_ml
            FROM fluidf.lm_cov l
            LEFT JOIN fluidf.lm_early_io e12 ON e12.patientunitstayid = l.patientunitstayid AND e12.wtype = 'e12'""",
                        connect("eicu"))
        d["sex"], d["sev"], d["unit_raw"] = d["gender"], d["apache"], d["unittype"]
        d["charlson"] = np.nan
    else:
        d = pd.read_sql("SELECT * FROM fluidf.lm_cov", connect("sicdb"))
        d["sex"], d["sev"], d["unit_raw"] = d["male"], d["saps3"], d["hospitalunit"]
        d["charlson"] = np.nan
    d = d[~(d["no_input72"].fillna(True) | d["no_output72"].fillna(True))].copy()
    b_all = 100 * d["net72_ml"] / (d["adm_wt_kg"] * 1000)
    return d[(b_all.abs() <= 25) & d["net12_ml"].notna()]


VARS = [("Age", "age"), ("Sex", "sex"),
        ("Severity score (MIMIC-IV day-1 SOFA; eICU APACHE IVa; SICdb SAPS 3)", "sev"),
        ("Charlson comorbidity index", "charlson"), ("Body mass index", "bmi"),
        ("Day-1 maximum lactate", "lactate_max"), ("Day-1 maximum creatinine", "creatinine_max"),
        ("Day-1 minimum albumin", "albumin_min"), ("Sepsis", "sepsis"), ("Surgical admission", "surgical"),
        ("Invasive ventilation before 72 h", "vent72"), ("Vasopressors before 72 h", "vaso72"),
        ("CRRT before 72 h", "crrt72"), ("Loop diuretics before 72 h", "loop72"), ("ICU type", "unit_raw")]


def fmt(k, n):
    if k == 0:
        return "0"
    if k < 10:
        return "<10"
    return f"{k:,} ({100 * k / n:.1f}%)"


rows = []
cols = {}
for db in ("MIMIC-IV", "eICU", "SICdb"):
    d = load(db)
    cols[db] = len(d)
    for lab, c in VARS:
        k = int(d[c].isna().sum()) if c in d else None
        rows.append({"db": db, "variable": lab, "n": len(d), "missing": k,
                     "shown": "not used" if (c == "charlson" and db != "MIMIC-IV") else fmt(k, len(d))})
res = pd.DataFrame(rows)
wide = res.pivot(index="variable", columns="db", values="shown").reindex([v[0] for v in VARS])[["MIMIC-IV", "eICU", "SICdb"]]
print(cols)
print(wide.to_string())
res.to_csv(os.path.join(OUT, "missing_covariates.csv"), index=False, encoding="utf-8-sig")
