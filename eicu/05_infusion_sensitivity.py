"""eICU 敏感性分析：泵入药物体积（infusiondrug）能否解释区间正偏倚（主分析 +0.19 kg）。

区间与主分析相同（12–36h，剔除可疑跳变、与前值相同、无入量或无出量记录）。比较：
  1. 主分析（只用 intakeoutput 的 nettotal）
  2. 上限：所有医院都加入 infusiondrug 体积（在 I/O 已记录泵入体积的医院会重复计数）
  3. 只在"I/O 很少记录泵入体积"的医院（<50% 的泵入患者有相应 I/O 条目）加入
  4. 只看"I/O 基本都记录泵入体积"的医院（≥90%），不加入
"""
import os
import warnings

import numpy as np
import pandas as pd
import psycopg2

warnings.filterwarnings("ignore")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
conn = psycopg2.connect(dbname="eicu")
RNG = np.random.default_rng(20261207)

p = pd.read_sql("""
SELECT p.patientunitstayid, p.wt1, p.wt2, p.gap_h, io.net_ml, io.no_input_rows, io.no_output_rows,
       COALESCE(wi.inf_ml, 0) AS inf_ml, c.hospitalid, hc.frac_io_has_drug_volume AS capture
FROM fluidf.pairs p
JOIN fluidf.win_io io ON io.wtype = 'pair' AND io.wid = p.pair_id
JOIN fluidf.cohort c ON c.patientunitstayid = p.patientunitstayid
LEFT JOIN fluidf.win_inf wi ON wi.wtype = 'pair' AND wi.wid = p.pair_id
LEFT JOIN fluidf.hosp_infcapture hc ON hc.hospitalid = c.hospitalid
""", conn)
p["dW"] = p["wt2"] - p["wt1"]
main = p[p["gap_h"].between(12, 36) & (p["dW"] != 0)
         & ~((p["dW"].abs() > 5) | (p["dW"].abs() > 0.10 * p["wt1"]))
         & ~(p["no_input_rows"] | p["no_output_rows"])].copy()


def ba(df, bal):
    d = (df["dW"] - bal).to_numpy()
    g = df["patientunitstayid"].to_numpy()
    codes, gi = np.unique(g, return_inverse=True)
    k, n = len(codes), len(d)
    m = np.bincount(gi)
    means = np.bincount(gi, weights=d) / m
    ms_w = np.sum((d - means[gi]) ** 2) / (n - k)
    ms_b = np.sum(m * (means - d.mean()) ** 2) / (k - 1)
    s2b = max((ms_b - ms_w) / ((n ** 2 - np.sum(m ** 2)) / ((k - 1) * n)), 0)
    sd = np.sqrt(s2b + ms_w)
    by = pd.Series(np.arange(n)).groupby(g).indices
    ids = list(by)
    bs = [d[np.concatenate([by[i] for i in RNG.choice(ids, len(ids))])].mean() for _ in range(300)]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return {"n_pairs": n, "n_patients": k, "bias": d.mean(), "bias_lo": lo, "bias_hi": hi,
            "loa_low": d.mean() - 1.96 * sd, "loa_high": d.mean() + 1.96 * sd,
            "pct_within_1kg": 100 * np.mean(np.abs(d) <= 1)}


low_cap = main["capture"].fillna(0) < 0.5
high_cap = main["capture"].fillna(0) >= 0.9
rows = []
for label, df, bal in [
    ("Main analysis (flowsheet net only)", main, main["net_ml"] / 1000),
    ("Upper bound: add infusion volume in all hospitals", main, (main["net_ml"] + main["inf_ml"]) / 1000),
    ("Add infusion volume only where flowsheet captures <50% of infusions", main,
     (main["net_ml"] + np.where(low_cap, main["inf_ml"], 0)) / 1000),
    ("Hospitals where flowsheet captures >=90% of infusions (no addition)", main[high_cap], main.loc[high_cap, "net_ml"] / 1000),
    ("Hospitals where flowsheet captures <50% of infusions (no addition)", main[low_cap], main.loc[low_cap, "net_ml"] / 1000),
    ("Hospitals where flowsheet captures <50% of infusions (with addition)", main[low_cap],
     (main.loc[low_cap, "net_ml"] + main.loc[low_cap, "inf_ml"]) / 1000),
]:
    if len(df) < 30:
        print(f"{label}: too few pairs ({len(df)})")
        continue
    r = ba(df, bal)
    r["analysis"] = label
    rows.append(r)
    print(f"{label:<72} pairs {r['n_pairs']:>6,}/{r['n_patients']:>5,}  bias {r['bias']:+.2f} ({r['bias_lo']:+.2f} to {r['bias_hi']:+.2f})"
          f"  LoA {r['loa_low']:+.2f} to {r['loa_high']:+.2f}  within 1 kg {r['pct_within_1kg']:.1f}%")
print(f"\nPairs with any infusiondrug volume: {100 * (main['inf_ml'] > 0).mean():.1f}%; "
      f"median volume among them {main.loc[main['inf_ml'] > 0, 'inf_ml'].median():.0f} mL; "
      f"pairs in low-capture hospitals {low_cap.sum():,}; in high-capture hospitals {high_cap.sum():,}")
pd.DataFrame(rows).to_csv(os.path.join(OUT, "eicu_infusion_sensitivity.csv"), index=False)
