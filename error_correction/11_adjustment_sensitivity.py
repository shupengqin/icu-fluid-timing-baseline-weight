"""Sensitivity of the 12-h split (Figure 3C) to the adjustment set, to high-missingness covariates and,
in MIMIC-IV, to the outcome definition.

Models (separate models for 0-12 h and 12-72 h balance, as in Figure 3C; joint model also reported):
  M1  age, sex, surgical admission, ICU type (+ hospital fixed effects in eICU)
  M2  M1 + admission severity score, comorbidity (MIMIC-IV), sepsis
  M3  full model of the main analysis (M2 + organ support before 72 h + day-1 laboratory values + BMI)
  M4  M3 without lactate, albumin and BMI (the covariates with the most missing values)
  M5  M3 without organ support before 72 h (possible mediators of early fluid)
  M4a M3 without albumin and BMI; M4b M3 without lactate; M2a M2 + day-1 lactate
  M6  M3, MIMIC-IV only: in-hospital death within 28 days (the eICU outcome definition)
Population and exposure definitions are those of 09_fixed_window_split_three_db.py (load() is reused).
"""
import os

import pandas as pd
import psycopg2

HERE = os.path.dirname(os.path.abspath(__file__))
_src = open(os.path.join(HERE, "09_fixed_window_split_three_db.py"), encoding="utf-8").read()
base = {"__file__": os.path.join(HERE, "09_fixed_window_split_three_db.py")}
exec(_src[:_src.index("\nrows = []")], base)  # definitions only (load, fit), without re-running script 09
load, fit = base["load"], base["fit"]
OUT = os.path.join(HERE, "results")

ORGAN = ["vent72", "vaso72", "crrt72", "loop72"]
LABS = ["lactate_max", "lactate_max_miss", "albumin_min", "albumin_min_miss", "bmi", "bmi_miss"]


def terms_of(cov):
    return [t.strip() for t in cov.split("+")]


def build(cov):
    full = terms_of(cov)
    hosp = [t for t in full if t.startswith("C(hosp)")]
    m1 = ["age", "male", "surgical", "C(unit)"] + hosp
    sev = [t for t in full if t in ("sev", "sev_miss", "charlson", "sepsis")]
    m2 = m1 + sev
    return {
        "M1 baseline": m1,
        "M2 + severity": m2,
        "M3 full": full,
        "M4 full without lactate, albumin, BMI": [t for t in full if t not in LABS],
        "M5 full without organ support": [t for t in full if t not in ORGAN],
        "M4a full without albumin and BMI": [t for t in full if t not in LABS[2:]],
        "M4b full without lactate": [t for t in full if t not in LABS[:2]],
        "M2a M2 + lactate": m2 + LABS[:2],
    }


def hosp_death_mimic(d):
    conn = psycopg2.connect(dbname="mimiciv31")
    h = pd.read_sql("""
        SELECT i.stay_id,
               (a.hospital_expire_flag = 1 AND a.deathtime <= i.intime + INTERVAL '28 days') AS death_hosp28
        FROM mimiciv_icu.icustays i JOIN mimiciv_hosp.admissions a USING (hadm_id)""", conn)
    return d.merge(h, on="stay_id", how="left")


rows = []
for db in ("MIMIC-IV", "eICU", "SICdb"):
    d, cov, cluster = load(db)
    specs = build(cov)
    for label, terms in specs.items():
        c = " + ".join(terms)
        for model, ex in (("separate", ["B_early12"]), ("separate", ["B_late12"]), ("joint", ["B_early12", "B_late12"])):
            for t, o, lo, hi in fit(d, ex, c, cluster):
                rows.append({"db": db, "adjustment": label, "model": model, "exposure": t, "n": len(d),
                             "deaths": int(d["death"].sum()), "OR": o, "lo": lo, "hi": hi})
    if db == "MIMIC-IV":
        h = hosp_death_mimic(d)
        h["death"] = h["death_hosp28"].fillna(False).astype(int)
        for model, ex in (("separate", ["B_early12"]), ("separate", ["B_late12"]), ("joint", ["B_early12", "B_late12"])):
            for t, o, lo, hi in fit(h, ex, cov, cluster):
                rows.append({"db": db, "adjustment": "M6 in-hospital death within 28 days", "model": model,
                             "exposure": t, "n": len(h), "deaths": int(h["death"].sum()), "OR": o, "lo": lo, "hi": hi})
res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "adjustment_sensitivity_12h.csv"), index=False, encoding="utf-8-sig")
res["est"] = res.apply(lambda r: f"{r.OR:.2f} ({r.lo:.2f}–{r.hi:.2f})", axis=1)
pd.set_option("display.width", 250)
print(res.pivot_table(index=["adjustment", "model", "exposure"], columns="db", values="est", aggfunc="first").to_string())
print(res.groupby(["db", "adjustment"])[["n", "deaths"]].first().to_string())
