"""Figure 1（队列流程图）与 Figure 3（不同基线体重与早/晚期出入量的 OR 森林图）。
数字取自 results/flow_counts.csv 与 error_correction/results/error_correction_results.csv（ICU 类型已统一）。"""
import os

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
EC = os.path.join(HERE, "..", "error_correction", "results", "error_correction_results.csv")
BT = os.path.join(HERE, "..", "error_correction", "results", "baseline_timing_both.csv")
FW = os.path.join(HERE, "..", "error_correction", "results", "fixed_window_split_three_db.csv")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
INK, MUTED, ACCENT = "#1f2933", "#52606d", "#b03a2e"

# ---------------------------------------------------------------- Figure 1
# 按期刊排版尺寸（17.8 cm 宽）作图；右侧标签写各队列进入的分析，与 Results 小节标题一致
flow = pd.read_csv(os.path.join(OUT, "flow_counts.csv"), index_col=0)["n"]
f = lambda k: f"{int(flow[k]):,}"  # noqa: E731
cols = {
    "MIMIC-IV v3.1 (single centre)": [
        (f"{f('MIMIC ICU stays')} ICU stays\n{f('MIMIC patients')} patients", None),
        (f"{f('MIMIC first stay >=48h adult')} first ICU stays,\nadult, ≥ 48 h", "Agreement of weight\nand balance; who is weighed"),
        (f"{f('MIMIC landmark (alive, in ICU at 72h, valid admission weight)')} alive and in ICU at 72 h,\nvalid admission weight", None),
        (f"{f('MIMIC complete 0-72h I/O')} with intake and\noutput charted 0–72 h", "Balance-based overload;\n12-h split (n = 17,449)"),
        (f"{f('MIMIC weighed day 3')} weighed on ICU day 3", "Weight-based overload"),
        ("3,701 also weighed on ICU day 0", "Regression calibration"),
        ("3,624 with balance charted from\nadmission to first measured weight", "Baseline timing;\nsplit at first weighing"),
    ],
    "eICU-CRD v2.0 (multicentre)": [
        (f"{f('eICU ICU stays')} ICU stays\n{f('eICU patients')} patients, 208 hospitals", None),
        (f"{f('eICU first stay >=48h adult')} first ICU stays,\nadult, ≥ 48 h (206 hospitals)", "Who is weighed"),
        (f"{f('eICU complete-hospital cohort')} in 36 hospitals with\ncomplete intake/output charting", "Agreement of weight\nand balance"),
        (f"{f('eICU landmark')} alive and in ICU at 72 h,\nvalid admission weight", None),
        (f"{f('eICU complete 0-72h I/O')} with intake and\noutput charted 0–72 h", "Balance-based overload;\n12-h split (n = 6,814)"),
        (f"{f('eICU weighed day 3')} weighed on ICU day 3", "Weight-based overload"),
        ("2,274 also weighed on ICU day 0", "Regression calibration"),
        ("2,262 with balance charted from\nadmission to first measured weight", "Baseline timing;\nsplit at first weighing"),
    ],
    # 第三队列：MIMIC-III CareVue（carevue/01_carevue_weight.sql）
    "MIMIC-III v1.4, CareVue 2001–2008": [
        ("37,776 CareVue ICU stays", None),
        ("12,511 first ICU stays,\nadult, ≥ 48 h", None),
        ("10,310 with recorded\nadmission weight", None),
        ("5,022 also with a measured\nweight on ICU day 0", "Admission weight vs\nfirst measured weight"),
    ],
    # 复现队列（replication/results/replication_flow.csv）
    "MIMIC-IV, replication of ref. 20": [
        ("23,578 Sepsis-3 within 24 h, first\nICU stay, adult, 2008–2019", None),
        ("14,555 with ICU stay ≥ 2 d", None),
        ("14,455 with admission weight", None),
        ("13,845 with intake and output\non ICU days 1–2", "Replication with the\npublished method"),
        ("5,893 with a measured\nweight on ICU day 0", "Measurement\ncorrections"),
    ],
    # 第四个数据库：SICdb（sicdb/02_sicdb_landmark.sql），只用于出入量的固定时间切分
    "SICdb v1.0.8, Salzburg 2013–2021": [
        ("27,350 ICU cases\n21,566 patients", None),
        ("21,441 first cases, adult", None),
        ("5,469 alive and in ICU at 72 h,\nvalid admission weight", None),
        ("5,259 with intake and\noutput charted 0–72 h", "Baseline characteristics"),
        ("5,083 with 0–72 h balance\nwithin ±25% of body weight", "12-h split of\ncharted balance"),
    ],
}
# 左列：A、C、E；右列：B、D（单位：英寸）
STEP, BH, BW, HEAD, GAP = 0.47, 0.36, 2.05, 0.30, 0.22
layout = {0: (0, 0), 1: (1, 0), 2: (0, 1), 3: (1, 1), 4: (0, 2)}
names = list(cols)
col_y = {0: 0.0, 1: 0.0}
pos = {}
for ci in (0, 2, 4, 1, 3):
    c = layout[ci][0]
    pos[ci] = col_y[c]
    col_y[c] += HEAD + len(cols[names[ci]]) * STEP + GAP
H = max(col_y.values()) - GAP + 0.05
W_IN = 7.0
fig = plt.figure(figsize=(W_IN, H))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W_IN)
ax.set_ylim(H, 0)
ax.axis("off")
for ci, title in enumerate(names):
    boxes = cols[title]
    x0 = 0.04 + layout[ci][0] * 3.52
    top = pos[ci]
    ax.text(x0, top + 0.12, f"{'ABCDE'[ci]}   {title}", ha="left", va="center", fontsize=7.8,
            fontweight="bold", color=INK)
    for bi, (txt, note) in enumerate(boxes):
        yc = top + HEAD + bi * STEP + BH / 2
        ax.add_patch(FancyBboxPatch((x0, yc - BH / 2), BW, BH, boxstyle="round,pad=0,rounding_size=0.04",
                                    fc="#f5f7fa", ec="#9aa5b1", lw=0.6))
        ax.text(x0 + BW / 2, yc, txt, ha="center", va="center", fontsize=6.6, color=INK, linespacing=1.15)
        if note:
            ax.plot([x0 + BW, x0 + BW + 0.08], [yc, yc], color="#9aa5b1", lw=0.6)
            ax.text(x0 + BW + 0.11, yc, note, ha="left", va="center", fontsize=6.2, color=MUTED, linespacing=1.15)
        if bi < len(boxes) - 1:
            ax.annotate("", xy=(x0 + BW / 2, yc + STEP - BH / 2), xytext=(x0 + BW / 2, yc + BH / 2),
                        arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.6, mutation_scale=6))
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"figure1_flow.{ext}"), dpi=600 if ext == "png" else None)

# ---------------------------------------------------------------- Figure 3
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
    ("A", "From admission weight\n(all weighed)", TWO, lambda db: ec_row(db, "体重定义", "naive（入科体重，全部 W）")),
    ("A", "From admission weight\n(validation subsample)", TWO, lambda db: bt_row(db, "X_A")),
    ("A", "From first measured weight", TWO, lambda db: bt_row(db, "X_T")),  # validation subsample, as Table S4
    ("A", "From first measured weight,\nregression calibration", TWO,
     lambda db: ec_row(db, "体重定义", "回归校准（全部 W，bootstrap CI）")),
    ("A", "From first measured weight\nminus balance charted before it", TWO, lambda db: bt_row(db, "X_Tadj")),
    ("B", "0–72 h (all weighed)", TWO, lambda db: ec_row(db, "出入量定义", "naive（入科体重，全部 W）")),
    ("B", "Before first measured weight", TWO, lambda db: bt_row(db, "B_early")),
    ("B", "First measured weight to 72 h", TWO, lambda db: bt_row(db, "B_late")),
    ("C", "0–72 h", THREE, lambda db: fw_row(db, "B_all")),
    ("C", "0–12 h", THREE, lambda db: fw_row(db, "B_early12")),
    ("C", "12–72 h", THREE, lambda db: fw_row(db, "B_late12")),
]
HEADS = {"A": "A  Weight change, by baseline", "B": "B  Charted balance, split at first measured weight",
         "C": "C  Charted balance, split at 12 h"}
colors = {"MIMIC-IV": "#2f6690", "eICU": "#c05621", "SICdb": "#2f855a"}
markers = {"MIMIC-IV": "s", "eICU": "o", "SICdb": "^"}
plt.rcParams.update({"font.size": 7})
fig, ax = plt.subplots(figsize=(7.0, 6.0))
y, ticks, labels, seen = 0.0, [], [], set()
for i, (panel, lab, dbs, get) in enumerate(rows):
    if i == 0 or rows[i - 1][0] != panel:
        if i:
            y -= 0.25
        ax.text(0.01, y, HEADS[panel], fontsize=7.4, fontweight="bold", color=INK, ha="left", va="center",
                transform=blended_transform_factory(fig.transFigure, ax.transData))
        y -= 0.85
    step = 0.28
    offs = [(len(dbs) - 1) / 2 * step - k * step for k in range(len(dbs))]
    for db, off in zip(dbs, offs):
        o, lo, hi = get(db)
        yy = y + off
        ax.plot([lo, hi], [yy, yy], color=colors[db], lw=1.1, solid_capstyle="round")
        ax.plot(o, yy, markers[db], color=colors[db], ms=4.2, mec="white", mew=0.5,
                label=db if db not in seen else None)
        seen.add(db)
        ax.text(1.03, yy, f"{o:.2f} ({lo:.2f}–{hi:.2f})", va="center", fontsize=6.6, color=INK,
                transform=ax.get_yaxis_transform())
    ticks.append(y)
    labels.append(lab)
    y -= 0.95 if len(dbs) == 2 else 1.1
ax.text(1.03, 0.0, "OR (95% CI)", fontsize=6.8, fontweight="bold", color=INK, va="center",
        transform=ax.get_yaxis_transform())
ax.set_xscale("log")
ax.set_xlim(0.45, 1.6)
ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4])
ax.set_xticklabels(["0.5", "0.6", "0.7", "0.8", "0.9", "1.0", "1.2", "1.4"])
ax.minorticks_off()
ax.axvline(1, color=MUTED, lw=0.6, ls="--")
ax.set_yticks(ticks)
ax.set_yticklabels(labels, fontsize=6.8, linespacing=1.1)
ax.tick_params(axis="y", length=0)
ax.set_ylim(y + 0.45, 0.4)
ax.set_xlabel("Odds ratio for 28-day mortality per 5% of body weight (log scale)")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=7, handletextpad=0.3)
for s_ in ("top", "right", "left"):
    ax.spines[s_].set_visible(False)
fig.subplots_adjust(left=0.30, right=0.80, top=0.95, bottom=0.08)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"figure3_forest.{ext}"), dpi=600 if ext == "png" else None)
print("figures written")
