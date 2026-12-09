"""Graphical abstract for Critical Care (about 920 x 300 px; drawn at 2x)."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results", "graphical_abstract.png")

INK, MUTED, GRID = "#1f2933", "#52606d", "#cbd2d9"
DB = {"MIMIC-IV": ("#2f6690", "s"), "eICU": ("#c05621", "o"), "SICdb": ("#2f855a", "^")}
# 12-h split, all landmark patients (Table S4 panel C, separate models)
EST = {
    "0–12 h": {"MIMIC-IV": (0.63, 0.59, 0.68), "eICU": (0.66, 0.57, 0.76), "SICdb": (0.73, 0.61, 0.88)},
    "12–72 h": {"MIMIC-IV": (1.44, 1.37, 1.51), "eICU": (1.28, 1.17, 1.40), "SICdb": (1.25, 1.14, 1.38)},
}
EARLY, LATE = "#e4e7eb", "#f5f7fa"

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
fig = plt.figure(figsize=(9.2, 3.0), dpi=200)

# ---- left: timeline schematic ----
ax = fig.add_axes([0.02, 0.22, 0.46, 0.70])
ax.set_xlim(-4, 76); ax.set_ylim(0, 11.5); ax.axis("off")
ax.text(-4, 11.4, "Where does fluid start to count?", fontsize=11, fontweight="bold", color=INK, va="top")
ax.add_patch(FancyBboxPatch((0, 4.2), 12, 1.6, boxstyle="round,pad=0,rounding_size=0.4", fc=EARLY, ec="none"))
ax.add_patch(FancyBboxPatch((12.3, 4.2), 59.7, 1.6, boxstyle="round,pad=0,rounding_size=0.4", fc=LATE, ec=GRID, lw=0.8))
ax.text(6, 5.0, "Early", ha="center", va="center", fontsize=9, color=INK, fontweight="bold")
ax.text(42, 5.0, "Later accumulation", ha="center", va="center", fontsize=9, color=INK, fontweight="bold")
for x, lab in ((0, "ICU\nadmission"), (12, "12 h"), (72, "72 h\nlandmark")):
    ax.plot([x, x], [3.9, 4.2], color=MUTED, lw=1)
    ax.text(x, 3.7, lab, ha="center", va="top", fontsize=8, color=MUTED)
# baselines
ax.annotate("Admission weight:\noften estimated,\nbefore resuscitation",
            xy=(0, 5.9), xytext=(-2, 8.4), fontsize=8, color=INK, ha="left", va="center",
            arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.9))
ax.annotate("First measured weight:\nmedian 11 h later, after\n1.7 L of fluid (MIMIC-IV)",
            xy=(11, 5.9), xytext=(28, 8.4), fontsize=8, color=INK, ha="left", va="center",
            arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.9, connectionstyle="arc3,rad=0.2"))
ax.text(-4, 1.3, "Weight gain from admission weight adds both parts: OR 1.00–1.05\n"
                  "Weight gain from first measured weight: OR 1.11–1.12",
        fontsize=8, color=INK, va="center")

# ---- right: dot plot ----
ax2 = fig.add_axes([0.57, 0.30, 0.33, 0.58])
ax2.set_xscale("log")
ax2.set_xlim(0.5, 1.6)
ticks = [0.5, 0.7, 1.0, 1.4]
ax2.set_xticks(ticks); ax2.set_xticklabels([f"{t:g}" for t in ticks])
ax2.minorticks_off()
ax2.axvline(1, color=MUTED, lw=0.8, ls="--")
ypos = {}
y = 0
for g in ("12–72 h", "0–12 h"):
    for k in ("SICdb", "eICU", "MIMIC-IV"):
        ypos[(g, k)] = y; y += 1
    y += 0.8
for (g, k), yy in ypos.items():
    est, lo, hi = EST[g][k]
    c, mk = DB[k]
    ax2.plot([lo, hi], [yy, yy], color=c, lw=2, solid_capstyle="round")
    ax2.plot(est, yy, marker=mk, color=c, ms=6, mec="white", mew=1)
    ax2.text(1.02, yy, k, fontsize=7.5, color=INK, va="center", ha="left", transform=ax2.get_yaxis_transform())
ax2.set_yticks([1, 4.8]); ax2.set_yticklabels(["Balance\n12–72 h", "Balance\n0–12 h"], fontsize=8.5, color=INK)
ax2.tick_params(axis="y", length=0)
ax2.tick_params(axis="x", labelsize=8, colors=MUTED)
for s in ("top", "right", "left"):
    ax2.spines[s].set_visible(False)
ax2.spines["bottom"].set_color(MUTED)
ax2.set_xlabel("OR for 28-day death per 5% of body weight", fontsize=8, color=MUTED)
ax2.set_title("Opposite associations in three databases", fontsize=11, fontweight="bold", color=INK, loc="left")

# ---- caption (≤ 30 words, part of the image) ----
fig.text(0.02, 0.04,
         "Early fluid (first 12 h) and later fluid (12–72 h) had opposite associations with 28-day mortality "
         "in three ICU databases; the baseline weight decides which a weight-based exposure captures.",
         fontsize=8, color=INK, wrap=True)
fig.savefig(OUT, dpi=200, facecolor="white")
print("written", OUT)
