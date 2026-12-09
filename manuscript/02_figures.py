"""Figure 1（队列流程图）与 Figure 2（不同基线体重与早/晚期出入量的 OR 森林图）。
数字取自 results/flow_counts.csv 与 error_correction/results/error_correction_results.csv（ICU 类型已统一）。"""
import os

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
EC = os.path.join(HERE, "..", "error_correction", "results", "error_correction_results.csv")
BT = os.path.join(HERE, "..", "error_correction", "results", "baseline_timing_both.csv")
FW = os.path.join(HERE, "..", "error_correction", "results", "fixed_window_split_three_db.csv")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
INK, MUTED, ACCENT = "#1f2933", "#52606d", "#b03a2e"

# ---------------------------------------------------------------- Figure 1
flow = pd.read_csv(os.path.join(OUT, "flow_counts.csv"), index_col=0)["n"]
f = lambda k: f"{int(flow[k]):,}"  # noqa: E731
cols = {
    "MIMIC-IV v3.1 (single centre)": [
        (f"{f('MIMIC ICU stays')} ICU stays\n{f('MIMIC patients')} patients", None),
        (f"{f('MIMIC first stay >=48h adult')} first ICU stays,\nadult, ≥ 48 h", "Layer 1 agreement\nLayer 2 weighing"),
        (f"{f('MIMIC landmark (alive, in ICU at 72h, valid admission weight)')} alive and in ICU at 72 h,\nvalid admission weight", None),
        (f"{f('MIMIC complete 0-72h I/O')} with intake and\noutput charted 0–72 h", "Layer 3: balance-based\nfluid overload"),
        (f"{f('MIMIC weighed day 3')} weighed on ICU day 3", "Layer 3: weight-based\nfluid overload"),
        ("3,701 also weighed on ICU day 0", "Validation subsample\n(error correction)"),
    ],
    "eICU-CRD v2.0 (multicentre)": [
        (f"{f('eICU ICU stays')} ICU stays\n{f('eICU patients')} patients, 208 hospitals", None),
        (f"{f('eICU first stay >=48h adult')} first ICU stays,\nadult, ≥ 48 h (206 hospitals)", "Layer 2 weighing\n(149 hospitals charting weight)"),
        (f"{f('eICU complete-hospital cohort')} in 36 hospitals with\ncomplete intake/output charting", "Layer 1 agreement"),
        (f"{f('eICU landmark')} alive and in ICU at 72 h,\nvalid admission weight", None),
        (f"{f('eICU complete 0-72h I/O')} with intake and\noutput charted 0–72 h", "Layer 3: balance-based\nfluid overload"),
        (f"{f('eICU weighed day 3')} weighed on ICU day 3", "Layer 3: weight-based\nfluid overload"),
        ("2,274 also weighed on ICU day 0", "Validation subsample\n(error correction)"),
    ],
    # 第三队列：MIMIC-III CareVue（carevue/01_carevue_weight.sql）
    "MIMIC-III v1.4, CareVue 2001–2008": [
        ("37,776 CareVue ICU stays", None),
        ("12,511 first ICU stays,\nadult, ≥ 48 h", None),
        ("10,310 with recorded\nadmission weight", None),
        ("5,022 also with a measured\nweight on ICU day 0", "Admission-weight\nreliability"),
    ],
    # 复现队列（replication/results/replication_flow.csv）
    "MIMIC-IV, replication of ref. 20": [
        ("23,578 Sepsis-3 within 24 h,\nfirst ICU stay, adult, 2008–2019", None),
        ("14,555 with ICU stay ≥ 2 d", None),
        ("14,455 with admission weight", None),
        ("13,845 with intake and output\non ICU days 1–2", "Replication\n(published method)"),
        ("5,893 with a measured\nweight on ICU day 0", "Measurement\ncorrections"),
    ],
    # 第四个数据库：SICdb（sicdb/02_sicdb_landmark.sql），只用于出入量的固定时间切分
    "SICdb v1.0.8, Salzburg 2013–2021": [
        ("27,350 ICU cases\n21,566 patients", None),
        ("21,441 first cases, adult", None),
        ("5,469 in ICU and alive at 72 h,\nvalid admission weight", None),
        ("5,259 with intake and\noutput charted 0–72 h", "Table 1"),
        ("5,083 with 0–72 h balance\nwithin ±25% of body weight", "Fixed-time split of\ncharted balance"),
    ],
}
# 面板：上排为主分析的两个数据库，中排为第三队列和复现队列，下排左为 SICdb
STEP = 1.0
fig, ax = plt.subplots(figsize=(12.5, 17.6))
ax.set_xlim(0, 12.5)
ax.set_ylim(-3.0, 15.6)
ax.axis("off")
for ci, (title, boxes) in enumerate(cols.items()):
    x0 = 0.2 + (ci % 2) * 6.3
    top = 15.2 if ci < 2 else (7.2 if ci < 4 else 2.4)
    ax.text(x0, top + 0.05, f"{'ABCDE'[ci]}   {title}", ha="left", va="center", fontsize=10.5,
            fontweight="bold", color=INK)
    step = STEP
    for bi, (txt, note) in enumerate(boxes):
        y = top - 0.75 - bi * step
        ax.add_patch(FancyBboxPatch((x0, y - 0.38), 3.1, 0.76, boxstyle="round,pad=0.02,rounding_size=0.06",
                                    fc="#f5f7fa", ec="#9aa5b1", lw=0.8))
        ax.text(x0 + 1.55, y, txt, ha="center", va="center", fontsize=8.6, color=INK)
        if note:
            ax.text(x0 + 3.2, y, note, ha="left", va="center", fontsize=7.8, color=ACCENT, style="italic")
        if bi < len(boxes) - 1:
            ax.annotate("", xy=(x0 + 1.55, y - step + 0.39), xytext=(x0 + 1.55, y - 0.39),
                        arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.8))
fig.savefig(os.path.join(OUT, "figure1_flow.png"), dpi=300, bbox_inches="tight")

# ---------------------------------------------------------------- Figure 2
# A：体重定义，不同基线；B：72 h 出入量按首次实测称重拆分；C：三库按入科后 12 h 固定切分
ec = pd.read_csv(EC)
bt = pd.read_csv(BT)
fw = pd.read_csv(FW)


def ec_row(db, expo, method):
    r = ec[(ec["db"] == db) & (ec["exposure"] == expo) & (ec["method"] == method)].iloc[0]
    return r["OR"], r["lo"], r["hi"]


def bt_row(db, expo, pop="validation"):
    r = bt[(bt["db"] == db) & (bt["exposure"] == expo) & (bt["population"] == pop)].iloc[0]
    return r["OR"], r["lo"], r["hi"]


def fw_row(db, expo):
    r = fw[(fw["db"] == db) & (fw["exposure"] == expo) & (fw["model"] == "separate")].iloc[0]
    return r["OR"], r["lo"], r["hi"]


TWO, THREE = ("MIMIC-IV", "eICU"), ("MIMIC-IV", "eICU", "SICdb")
rows = [
    ("A", "From admission weight (all weighed)", TWO, lambda db: ec_row(db, "体重定义", "naive（入科体重，全部 W）")),
    ("A", "From first measured weight (validation subsample)", TWO,
     lambda db: bt_row(db, "X_T")),  # same validation subsample as the fluid-adjusted row and Table S4
    ("A", "From first measured weight, regression calibration", TWO,
     lambda db: ec_row(db, "体重定义", "回归校准（全部 W，bootstrap CI）")),
    ("A", "From first measured weight minus fluid charted\nsince admission weight (validation subsample)", TWO,
     lambda db: bt_row(db, "X_Tadj")),
    ("B", "0–72 h (all weighed)", TWO, lambda db: ec_row(db, "出入量定义", "naive（入科体重，全部 W）")),
    ("B", "Before the first measured weight", TWO, lambda db: bt_row(db, "B_early")),
    ("B", "From the first measured weight to 72 h", TWO, lambda db: bt_row(db, "B_late")),
    ("C", "0–72 h", THREE, lambda db: fw_row(db, "B_all")),
    ("C", "0–12 h after ICU admission", THREE, lambda db: fw_row(db, "B_early12")),
    ("C", "12–72 h after ICU admission", THREE, lambda db: fw_row(db, "B_late12")),
]
HEADS = {"A": "A   Weight change", "B": "B   Charted net balance, split at the first measured weight",
         "C": "C   Charted net balance, split at 12 h (all landmark patients)"}
colors = {"MIMIC-IV": "#2f6690", "eICU": "#c05621", "SICdb": "#2f855a"}
markers = {"MIMIC-IV": "s", "eICU": "o", "SICdb": "^"}
fig, ax = plt.subplots(figsize=(11.5, 8.0))
y, ticks, labels, seen = 0.0, [], [], set()
for i, (panel, lab, dbs, get) in enumerate(rows):
    if i == 0 or rows[i - 1][0] != panel:
        ax.text(-0.02, y, HEADS[panel], fontsize=9, fontweight="bold", color=INK, ha="right", va="center",
                transform=ax.get_yaxis_transform())
        y -= 0.9
    step = 0.3
    offs = [(len(dbs) - 1) / 2 * step - k * step for k in range(len(dbs))]
    for db, off in zip(dbs, offs):
        o, lo, hi = get(db)
        yy = y + off
        ax.plot([lo, hi], [yy, yy], color=colors[db], lw=1.4)
        ax.plot(o, yy, markers[db], color=colors[db], ms=5.5, label=db if db not in seen else None)
        seen.add(db)
        ax.text(1.03, yy, f"{o:.2f} ({lo:.2f}–{hi:.2f})", va="center", fontsize=7.6, color=colors[db],
                transform=ax.get_yaxis_transform())
    ticks.append(y)
    labels.append(lab)
    y -= 1.0 if len(dbs) == 2 else 1.15
ax.set_xscale("log")
ax.set_xlim(0.45, 1.6)
ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4])
ax.set_xticklabels(["0.5", "0.6", "0.7", "0.8", "0.9", "1.0", "1.2", "1.4"])
ax.minorticks_off()
ax.axvline(1, color=MUTED, lw=0.8, ls="--")
ax.set_yticks(ticks)
ax.set_yticklabels(labels, fontsize=8.2)
ax.set_ylim(y + 0.4, 0.5)
ax.set_xlabel("Odds ratio for 28-day mortality per 5% of body weight (95% CI, log scale)")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=8.6)
for s_ in ("top", "right"):
    ax.spines[s_].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "figure2_forest.png"), dpi=300, bbox_inches="tight")
print("figures written")
