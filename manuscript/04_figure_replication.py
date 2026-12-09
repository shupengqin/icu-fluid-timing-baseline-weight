"""Figure 4: replication of the published MIMIC-IV analysis (A) and effect of measurement corrections (B).
Numbers from replication/results/replication_or_by_day.csv and replication_bootstrap.csv (Additional file 1: Tables S6-S7)."""
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
REP = os.path.join(HERE, "..", "replication", "results")
INK, MUTED = "#1f2933", "#52606d"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7})

d = pd.read_csv(os.path.join(REP, "replication_or_by_day.csv"))
bt = pd.read_csv(os.path.join(REP, "replication_bootstrap.csv"))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 3.1), gridspec_kw={"width_ratios": [1.45, 1]})

# A: published estimates vs replication, days 1-7
r = d[d["analysis"] == "V1 原文口径（全部）"].sort_values("day")
x = r["day"].to_numpy()
a1.plot(x - 0.12, r["paper_overload_OR"], "D", ms=4.2, mfc="white", mec=INK, mew=0.9, ls="none",
        label="Published [20]")
a1.vlines(x + 0.12, r["overload_lo"], r["overload_hi"], color="#2f6690", lw=1.1)
a1.plot(x + 0.12, r["overload_OR"], "s", ms=4.2, color="#2f6690", mec="white", mew=0.5, ls="none",
        label="Replication (95% CI)")
for xi, n in zip(x, r["n"]):
    a1.text(xi, 0.47, f"{n:,}", ha="center", va="bottom", fontsize=5.8, color=MUTED)
a1.text(0.4, 0.47, "n", ha="center", va="bottom", fontsize=5.8, color=MUTED)
a1.set_xticks(x)
a1.set_xlim(0.2, 7.6)
a1.set_xlabel("ICU day")
a1.set_title("A  Replication of the published analysis", loc="left", fontsize=7.4,
             fontweight="bold", color=INK)

# B: three measurement methods in patients with a measured day-0 weight, days 1-3
meth = [("V1 原文口径（有实测体重者）", "Published method", "o", "#9fb3c8"),
        ("V2 原文出入量 + 实测体重", "Measured weight", "s", "#486581"),
        ("V4 校正出入量 + 实测体重", "Measured weight +\ncorrected intake/output", "D", "#102a43")]
for k, (key, lab, mk, col) in enumerate(meth):
    s = d[(d["analysis"] == key) & (d["day"] <= 3)].sort_values("day")
    xx = s["day"].to_numpy() + (k - 1) * 0.22
    a2.vlines(xx, s["overload_lo"], s["overload_hi"], color=col, lw=1.1)
    a2.plot(xx, s["overload_OR"], mk, ms=4.2, color=col, mec="white", mew=0.5, ls="none", label=lab)
both = bt[bt["comparison"].str.startswith("V4")].sort_values("day")
for _, b in both.iterrows():
    p = "P < 0.001" if b["p_boot"] < 0.001 else f"P = {b['p_boot']:.3f}"
    a2.text(b["day"], 2.62, f"{b['ratio_of_OR']:.2f}\n({b['ratio_lo']:.2f}–{b['ratio_hi']:.2f})\n{p}",
            ha="center", va="top", fontsize=5.8, color=INK, linespacing=1.1)
for xi, n in zip((1, 2, 3), (5893, 5893, 5085)):
    a2.text(xi, 0.47, f"{n:,}", ha="center", va="bottom", fontsize=5.8, color=MUTED)
a2.set_xticks([1, 2, 3])
a2.text(2, 2.95, "Ratio of ORs, both corrections vs published method", ha="center", va="top", fontsize=5.8,
        color=MUTED)
a2.set_xlim(0.45, 3.55)
a2.set_xlabel("ICU day")
a2.set_title("B  Measurement corrections", loc="left", fontsize=7.4,
             fontweight="bold", color=INK)

for ax in (a1, a2):
    ax.set_yscale("log")
    ax.set_ylim(0.45, 3.0)
    ax.set_yticks([0.5, 0.7, 1.0, 1.5, 2.0, 3.0])
    ax.set_yticklabels(["0.5", "0.7", "1.0", "1.5", "2.0", "3.0"])
    ax.minorticks_off()
    ax.axhline(1, color=MUTED, lw=0.6, ls="--")
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
a1.set_ylabel("OR for in-hospital death, overload\n(> 10% vs 0–10% of body weight; log scale)")
a1.legend(loc="upper left", frameon=False, fontsize=6.4, handletextpad=0.3, bbox_to_anchor=(0.0, 0.97))
a2.legend(loc="lower right", frameon=False, fontsize=6.1, handletextpad=0.3, bbox_to_anchor=(1.02, 0.07),
          labelspacing=0.5)
fig.tight_layout(w_pad=1.5)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"figure4_replication.{ext}"), dpi=600 if ext == "png" else None)
print(r[["day", "n", "overload_OR", "overload_lo", "overload_hi", "paper_overload_OR"]].round(2).to_string())
