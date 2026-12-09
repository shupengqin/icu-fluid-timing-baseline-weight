"""Figure 2: Bland–Altman plots of weight change minus charted net balance, MIMIC-IV and eICU-CRD.
Same selections as layer1/03_analysis.py, layer1/06_cum_day0_and_figure.py and eicu/03_analysis.py (Table 3)."""
import os

import matplotlib
import numpy as np
import pandas as pd
import psycopg2

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
INK, MUTED = "#1f2933", "#52606d"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7})


def ba_moments(d, g):
    codes, g_idx = np.unique(g, return_inverse=True)
    k, n = len(codes), len(d)
    m = np.bincount(g_idx)
    means = np.bincount(g_idx, weights=d) / m
    ms_w = np.sum((d - means[g_idx]) ** 2) / (n - k) if n > k else 0.0
    ms_b = np.sum(m * (means - d.mean()) ** 2) / (k - 1)
    divisor = (n ** 2 - np.sum(m ** 2)) / ((k - 1) * n)
    s2_b = max((ms_b - ms_w) / divisor, 0.0)
    return d.mean(), np.sqrt(s2_b + ms_w)


def mimic():
    conn = psycopg2.connect(host="localhost", port=5442, user="postgres", password="postgres", dbname="mimiciv31")
    q = lambda s: pd.read_sql(s, conn)  # noqa: E731
    pairs = q("""
    SELECT p.stay_id AS sid, p.wt1, p.wt2, io.net_ml, io.no_input_rows, io.no_output_rows
    FROM fluidf.pairs p JOIN fluidf.win_io io ON io.wtype = 'pair' AND io.wid = p.pair_id
    WHERE p.gap_h BETWEEN 12 AND 36""")
    pairs["dW"] = pairs["wt2"] - pairs["wt1"]
    pairs = pairs[~(pairs["no_input_rows"] | pairs["no_output_rows"]) & (pairs["dW"] != 0)
                  & ~((pairs["dW"].abs() > 5) | (pairs["dW"].abs() > 0.10 * pairs["wt1"]))]
    ca = q("""
    SELECT io.stay_id AS sid, a.adm_wt_kg AS base, w.wt_kg AS wt3, io.net_ml, io.no_input_rows, io.no_output_rows
    FROM fluidf.win_io io JOIN fluidf.adm_wt a USING (stay_id)
    JOIN fluidf.wt_events w ON w.stay_id = io.stay_id AND w.charttime = io.t_end
    WHERE io.wtype = 'cum_d3'""")
    c0 = q("""
    SELECT io.stay_id AS sid, w0.wt_kg AS base, w3.wt_kg AS wt3, io.net_ml, io.no_input_rows, io.no_output_rows
    FROM fluidf.win2_io io
    JOIN fluidf.wt_events w0 ON w0.stay_id = io.stay_id AND w0.icu_day = 0
    JOIN fluidf.wt_events w3 ON w3.stay_id = io.stay_id AND w3.icu_day = 2
    WHERE io.wtype = 'cum0_d3'""")
    return pairs, ca, c0


def eicu():
    conn = psycopg2.connect(host="localhost", port=5442, user="postgres", password="postgres", dbname="eicu")
    q = lambda s: pd.read_sql(s, conn)  # noqa: E731
    pairs = q("""
    SELECT p.patientunitstayid AS sid, p.wt1, p.wt2, io.net_ml, io.no_input_rows, io.no_output_rows
    FROM fluidf.pairs p JOIN fluidf.win_io io ON io.wtype = 'pair' AND io.wid = p.pair_id
    JOIN fluidf.cohort c ON c.patientunitstayid = p.patientunitstayid
    WHERE p.gap_h BETWEEN 12 AND 36""")
    pairs["dW"] = pairs["wt2"] - pairs["wt1"]
    pairs = pairs[~(pairs["no_input_rows"] | pairs["no_output_rows"]) & (pairs["dW"] != 0)
                  & ~((pairs["dW"].abs() > 5) | (pairs["dW"].abs() > 0.10 * pairs["wt1"]))]
    ca = q("""
    SELECT io.patientunitstayid AS sid, c.admissionweight AS base, w.wt_kg AS wt3, io.net_ml,
           io.no_input_rows, io.no_output_rows
    FROM fluidf.win_io io JOIN fluidf.cohort c USING (patientunitstayid)
    JOIN fluidf.wt_events w ON w.patientunitstayid = io.patientunitstayid AND w.off = io.t_end
    WHERE io.wtype = 'cum_d3' AND c.admissionweight BETWEEN 30 AND 250""")
    c0 = q("""
    SELECT io.patientunitstayid AS sid, w0.wt_kg AS base, w3.wt_kg AS wt3, io.net_ml,
           io.no_input_rows, io.no_output_rows
    FROM fluidf.win_io io
    JOIN fluidf.wt_events w0 ON w0.patientunitstayid = io.patientunitstayid AND w0.icu_day = 0
    JOIN fluidf.wt_events w3 ON w3.patientunitstayid = io.patientunitstayid AND w3.icu_day = 2
    WHERE io.wtype = 'cum0_d3'""")
    return pairs, ca, c0


def cum(df):
    df = df.copy()
    df["dW"] = df["wt3"] - df["base"]
    return df[~((df["dW"].abs() > 0.25 * df["base"]) | df["no_input_rows"] | df["no_output_rows"])]


data = {}
for name, fn in (("MIMIC-IV", mimic), ("eICU-CRD", eicu)):
    pairs, ca, c0 = fn()
    data[name] = [pairs, cum(ca), cum(c0)]

COLS = [("Consecutive weighings 12–36 h apart", 8, 10),
        ("Admission weight to ICU day 3", 20, 25),
        ("First measured weight to ICU day 3", 20, 25)]
TITLES = ["Consecutive weighings\n12–36 h apart", "Admission weight\nto ICU day 3", "First measured weight\nto ICU day 3"]
fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.9), sharex="col", sharey="col")
summary = []
for r, (db, dfs) in enumerate(data.items()):
    for c, (df, (title, xl, yl)) in enumerate(zip(dfs, COLS)):
        ax = axes[r, c]
        bal = df["net_ml"] / 1000
        mean_ = (df["dW"] + bal) / 2
        diff_ = df["dW"] - bal
        inside = mean_.between(-xl, xl) & diff_.between(-yl, yl)
        ax.hexbin(mean_[inside], diff_[inside], gridsize=36, bins="log", cmap="Blues", mincnt=1,
                  extent=(-xl, xl, -yl, yl), linewidths=0)
        b, sd = ba_moments(diff_.to_numpy(), df["sid"].to_numpy())
        lo, hi = b - 1.96 * sd, b + 1.96 * sd
        ax.axhline(0, color=MUTED, lw=0.6)
        ax.axhline(b, color=INK, lw=0.9)
        for y in (lo, hi):
            ax.axhline(y, color=INK, lw=0.8, ls="--")
        ax.set_xlim(-xl, xl)
        ax.set_ylim(-yl, yl)
        npat = df["sid"].nunique()
        nlab = f"{len(df):,} pairs, {npat:,} patients" if c == 0 else f"{len(df):,} patients"
        ax.text(0.03, 0.97, f"{'ABCDEF'[r * 3 + c]}", transform=ax.transAxes, fontweight="bold", fontsize=8,
                va="top", color=INK)
        ax.text(0.97, 0.03, f"{nlab}\nbias {b:+.2f} kg; LoA {lo:+.1f} to {hi:+.1f} kg".replace("-", "−"),
                transform=ax.transAxes, ha="right", va="bottom", fontsize=5.8, color=INK,
                bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5))
        if r == 0:
            ax.set_title(TITLES[c], fontsize=7, color=INK)
        if c == 0:
            ax.set_ylabel(f"{db}\nWeight change − balance (kg)", fontsize=7)
        if r == 1:
            ax.set_xlabel("Mean of weight change and balance (kg)", fontsize=6.8)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        summary.append((db, title, len(df), npat, round(b, 2), round(lo, 2), round(hi, 2),
                        round(100 * (~inside).mean(), 1)))
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"figure2_bland_altman.{ext}"), dpi=600, bbox_inches="tight")
print(pd.DataFrame(summary, columns=["db", "panel", "n", "patients", "bias", "loa_lo", "loa_hi", "pct_outside"]))
