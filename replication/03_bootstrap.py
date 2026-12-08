"""复现研究的 bootstrap 检验：换体重分母 / 出入量口径后，超负荷组 OR 的变化是否超出抽样误差。

人群：有第 0 天实测体重的患者（与 02_replicate.py 第三节相同）。
对第 1–3 天，在同一 bootstrap 样本中分别拟合 V1（原文口径）、V2（实测体重）、V4（校正出入量 + 实测体重），
统计量 = OR 比值（V2/V1、V4/V1），即 log OR 之差；以患者为单位重抽样 1,000 次，
报告百分位 95% CI 和双侧 bootstrap P 值（比值 ≤1 与 ≥1 两侧比例的较小者 × 2）。
"""
import os
import time
import warnings

import numpy as np
import pandas as pd
import psycopg2
import statsmodels.api as sm
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
RNG = np.random.default_rng(20261208)
N_BOOT = 1000
conn = psycopg2.connect(dbname="mimiciv31")

# ---------------------------------------------------------------- 与 02_replicate.py 相同的数据准备
coh = pd.read_sql("SELECT * FROM fluidf.rep_cohort", conn)
day = pd.read_sql("SELECT * FROM fluidf.rep_daily", conn)
cov = pd.read_sql("SELECT * FROM fluidf.rep_cov", conn)
coh = coh[(coh["los_h"] >= 48) & coh["adm_wt"].between(30, 300)]
d12 = day[day["day"] <= 2].groupby("stay_id").agg(
    i=("in_orig_ml", lambda s: s.notna().all()), o=("out_orig_ml", lambda s: s.notna().all()))
coh = coh[coh["stay_id"].isin(d12[d12["i"] & d12["o"]].index)]
df = coh.merge(cov, on="stay_id")
df["death"] = df["hospital_expire_flag"].astype(int)
df["male"] = (df["gender"] == "M").astype(int)
r = df["race"].fillna("").str.upper()
df["race3"] = np.where(r.str.contains("WHITE"), "white", np.where(r.str.contains("BLACK"), "black", "other"))
for c in ("chf", "copd", "renal_disease", "liver_disease", "diabetes", "tumor"):
    df[c] = df[c].fillna(0).astype(int)
for c in ("mv", "rrt", "vaso"):
    df[c] = df[c].astype(int)
for c in ("sofa", "sapsii"):
    df[c] = df[c].fillna(df[c].median())

day = day[day["stay_id"].isin(df["stay_id"])].sort_values(["stay_id", "day"]).copy()
day["valid"] = (day["hours"] >= 8).groupby(day["stay_id"]).cummin()
day = day[day["valid"]].copy()
scale = 24 / day["hours"].clip(upper=24)
day["bal_orig_l"] = (day["in_orig_ml"].fillna(0) - day["out_orig_ml"].fillna(0)) * scale / 1000
day["bal_corr_l"] = (day["in_corr_ml"].fillna(0) - day["out_corr_ml"].fillna(0) - day["crrt_ml"]) * scale / 1000
day["cum_orig_l"] = day.groupby("stay_id")["bal_orig_l"].cumsum()
day["cum_corr_l"] = day.groupby("stay_id")["bal_corr_l"].cumsum()
day = day.merge(df[["stay_id", "adm_wt", "wt_d0_measured"]], on="stay_id")
day = day[day["wt_d0_measured"].notna()]


def grp(x):
    return np.select([x < 0, x > 10], ["negative", "overload"], "balance")


day["g_V1"] = grp(100 * day["cum_orig_l"] / day["adm_wt"])
day["g_V2"] = grp(100 * day["cum_orig_l"] / day["wt_d0_measured"])
day["g_V4"] = grp(100 * day["cum_corr_l"] / day["wt_d0_measured"])

COV = ("age + male + C(race3) + sofa + sapsii + chf + copd + renal_disease + liver_disease + diabetes + tumor"
       " + mv + rrt + vaso")
COVCOLS = ["death", "age", "male", "race3", "sofa", "sapsii", "chf", "copd", "renal_disease", "liver_disease",
           "diabetes", "tumor", "mv", "rrt", "vaso"]


def log_or(s, gcol):
    s = s.assign(over=(s[gcol] == "overload").astype(int), neg=(s[gcol] == "negative").astype(int))
    m = smf.glm(f"death ~ over + neg + {COV}", s, family=sm.families.Binomial()).fit()
    return m.params["over"]


rows = []
for k in (1, 2, 3):
    base = day[day["day"] == k][["stay_id", "g_V1", "g_V2", "g_V4"]].merge(df[["stay_id"] + COVCOLS], on="stay_id")
    base = base.reset_index(drop=True)
    est = {v: log_or(base, f"g_{v}") for v in ("V1", "V2", "V4")}
    t0, bs = time.time(), []
    n = len(base)
    for _ in range(N_BOOT):
        s = base.iloc[RNG.integers(0, n, n)].reset_index(drop=True)
        try:
            bs.append([log_or(s, f"g_{v}") for v in ("V1", "V2", "V4")])
        except Exception:
            continue
    bs = np.array(bs)
    for a, b, lab in ((1, 0, "V2 / V1（只换实测体重）"), (2, 0, "V4 / V1（实测体重 + 校正出入量）")):
        diff = bs[:, a] - bs[:, b]
        lo, hi = np.percentile(np.exp(diff), [2.5, 97.5])
        p = min(1.0, 2 * min((diff <= 0).mean(), (diff >= 0).mean()))
        point = np.exp(est[["V1", "V2", "V4"][a]] - est["V1"])
        rows.append({"day": k, "comparison": lab, "n": n, "n_boot": len(bs),
                     "OR_V1": np.exp(est["V1"]), "OR_alt": np.exp(est[["V1", "V2", "V4"][a]]),
                     "ratio_of_OR": point, "ratio_lo": lo, "ratio_hi": hi, "p_boot": p,
                     "alt_OR_boot_lo": np.exp(np.percentile(bs[:, a], 2.5)),
                     "alt_OR_boot_hi": np.exp(np.percentile(bs[:, a], 97.5))})
        print(f"第 {k} 天 {lab:<26} n={n:,}  OR {np.exp(est['V1']):.2f} → {np.exp(est[['V1','V2','V4'][a]]):.2f}  "
              f"OR 比值 {point:.2f}（95% CI {lo:.2f}–{hi:.2f}）  P={p:.3f}  [{len(bs)} 次，{time.time() - t0:.0f}s]",
              flush=True)

pd.DataFrame(rows).to_csv(os.path.join(OUT, "replication_bootstrap.csv"), index=False, encoding="utf-8-sig")
