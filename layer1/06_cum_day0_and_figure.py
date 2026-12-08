"""第一层补充：
1. 累积一致性的敏感性分析——以第 0 天首次实测每日体重为起点（而非可能为估计值的入科体重），到第 3 天体重；
2. 重画 Bland–Altman 图（累积面板放宽坐标范围，避免截断造成边缘堆积），并加入第 0 天起点面板。
"""
import os
import warnings

import matplotlib
import numpy as np
import pandas as pd
import psycopg2

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

warnings.filterwarnings("ignore")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
RNG = np.random.default_rng(20261109)
conn = psycopg2.connect(dbname="mimiciv31")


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


def summarise(label, dW, bal, g, boot=300):
    diff = (dW - bal).to_numpy()
    b, sd = ba_moments(diff, g.to_numpy())
    bs = []
    for _ in range(boot):
        idx = RNG.integers(0, len(diff), len(diff))   # 每人一行，患者 bootstrap 即行 bootstrap
        bb, ss = ba_moments(diff[idx], np.arange(len(idx)))
        bs.append((bb, bb - 1.96 * ss, bb + 1.96 * ss))
    lo, hi = np.percentile(np.array(bs), [2.5, 97.5], axis=0)
    ccc = 2 * np.cov(dW, bal, bias=True)[0, 1] / (dW.var(ddof=0) + bal.var(ddof=0) + (dW.mean() - bal.mean()) ** 2)
    r = {"analysis": label, "n": len(diff), "mean_dW": dW.mean(), "mean_bal": bal.mean(),
         "bias": b, "bias_ci": f"{lo[0]:.2f} to {hi[0]:.2f}", "loa_low": b - 1.96 * sd, "loa_high": b + 1.96 * sd,
         "mae": np.abs(diff).mean(), "pct_within_1kg": 100 * np.mean(np.abs(diff) <= 1),
         "pct_within_2kg": 100 * np.mean(np.abs(diff) <= 2), "ccc": ccc}
    print(f"{label:<44} n={r['n']:,} 偏倚 {b:+.2f} ({r['bias_ci']}) LoA {r['loa_low']:+.2f} 至 {r['loa_high']:+.2f} "
          f"MAE {r['mae']:.2f} ±1kg {r['pct_within_1kg']:.1f}% ±2kg {r['pct_within_2kg']:.1f}% CCC {ccc:.2f}")
    return r


# 第 0 天起点：第 0 天首次每日体重 → 第 3 天首次每日体重
c0 = pd.read_sql("""
SELECT io.stay_id, w0.wt_kg AS wt0, w3.wt_kg AS wt3, io.net_ml, io.no_input_rows, io.no_output_rows,
       EXTRACT(EPOCH FROM (io.t_end - io.t_start)) / 3600.0 AS gap_h, (io.crrt_uf_ml > 0) AS crrt
FROM fluidf.win2_io io
JOIN fluidf.wt_events w0 ON w0.stay_id = io.stay_id AND w0.icu_day = 0
JOIN fluidf.wt_events w3 ON w3.stay_id = io.stay_id AND w3.icu_day = 2
WHERE io.wtype = 'cum0_d3'
""", conn)
c0["dW"] = c0["wt3"] - c0["wt0"]
c0["bal"] = c0["net_ml"] / 1000
c0["bal_500"] = (c0["net_ml"] - 500 * c0["gap_h"] / 24) / 1000
keep = ~(c0["no_input_rows"] | c0["no_output_rows"]) & (c0["dW"].abs() <= 0.25 * c0["wt0"])
c0 = c0[keep]

# 入科体重起点（与 03_analysis 同口径），仅用于同一批患者的对照
ca = pd.read_sql("""
SELECT io.stay_id, a.adm_wt_kg, w.wt_kg AS wt3, io.net_ml, io.no_input_rows, io.no_output_rows,
       EXTRACT(EPOCH FROM (io.t_end - io.t_start)) / 3600.0 AS gap_h
FROM fluidf.win_io io
JOIN fluidf.adm_wt a USING (stay_id)
JOIN fluidf.wt_events w ON w.stay_id = io.stay_id AND w.charttime = io.t_end
WHERE io.wtype = 'cum_d3'
""", conn)
ca["dW"] = ca["wt3"] - ca["adm_wt_kg"]
ca["bal"] = ca["net_ml"] / 1000
ca = ca[~(ca["no_input_rows"] | ca["no_output_rows"]) & (ca["dW"].abs() <= 0.25 * ca["adm_wt_kg"])]

# 入科体重与第 0 天实测体重的差异（入科体重是否可靠）
aw = pd.read_sql("""
SELECT a.adm_wt_kg, w0.wt_kg AS wt0, EXTRACT(EPOCH FROM (w0.charttime - a.charttime)) / 3600.0 AS gap_h
FROM fluidf.adm_wt a JOIN fluidf.wt_events w0 ON w0.stay_id = a.stay_id AND w0.icu_day = 0
""", conn)
aw["d"] = aw["wt0"] - aw["adm_wt_kg"]
print(f"入科体重 vs 第 0 天首次实测体重（n={len(aw):,}，间隔中位数 {aw['gap_h'].median():.1f}h）："
      f"完全相同 {100 * (aw['d'] == 0).mean():.1f}%，|差| >2 kg {100 * (aw['d'].abs() > 2).mean():.1f}%，"
      f"|差| >5 kg {100 * (aw['d'].abs() > 5).mean():.1f}%，差值 SD {aw['d'].std():.2f} kg")
print(f"入科体重为整数 kg 的比例 {100 * np.isclose(aw['adm_wt_kg'] % 1, 0).mean():.1f}%，"
      f"第 0 天实测体重为整数 kg 的比例 {100 * np.isclose(aw['wt0'] % 1, 0).mean():.1f}%")

rows = [
    summarise("累积 d3：入科体重起点（全部）", ca["dW"], ca["bal"], ca["stay_id"]),
    summarise("累积 d3：入科体重起点（与第0天起点同一批患者）", ca[ca["stay_id"].isin(c0["stay_id"])]["dW"],
              ca[ca["stay_id"].isin(c0["stay_id"])]["bal"], ca[ca["stay_id"].isin(c0["stay_id"])]["stay_id"]),
    summarise("累积 d3：第 0 天实测体重起点", c0["dW"], c0["bal"], c0["stay_id"]),
    summarise("累积 d3：第 0 天起点，500 mL/天", c0["dW"], c0["bal_500"], c0["stay_id"]),
    summarise("累积 d3：第 0 天起点，排除 CRRT", c0.loc[~c0["crrt"], "dW"], c0.loc[~c0["crrt"], "bal"],
              c0.loc[~c0["crrt"], "stay_id"]),
]
pd.DataFrame(rows).to_csv(os.path.join(OUT, "layer1_cum_day0_sensitivity.csv"), index=False, encoding="utf-8-sig")

# ---------------------------------------------------------------- 重画 Bland–Altman 图
pairs = pd.read_sql("""
SELECT p.stay_id, p.wt1, p.wt2, p.gap_h, io.net_ml, io.no_input_rows, io.no_output_rows
FROM fluidf.pairs p JOIN fluidf.win_io io ON io.wtype = 'pair' AND io.wid = p.pair_id
WHERE p.gap_h BETWEEN 12 AND 36
""", conn)
pairs["dW"] = pairs["wt2"] - pairs["wt1"]
pairs["bal"] = pairs["net_ml"] / 1000
pairs = pairs[~(pairs["no_input_rows"] | pairs["no_output_rows"]) & (pairs["dW"] != 0)
              & ~((pairs["dW"].abs() > 5) | (pairs["dW"].abs() > 0.10 * pairs["wt1"]))]

panels = [("A  Interval pairs (12–36 h)", pairs, 8, 10),
          ("B  Cumulative, admission weight → day 3", ca, 20, 25),
          ("C  Cumulative, measured day-0 weight → day 3", c0, 20, 25)]
fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
for ax, (title, df, xl, yl) in zip(axes, panels):
    mean_ = (df["dW"] + df["bal"]) / 2
    diff_ = df["dW"] - df["bal"]
    inside = mean_.between(-xl, xl) & diff_.between(-yl, yl)
    ax.hexbin(mean_[inside], diff_[inside], gridsize=55, bins="log", cmap="Blues", mincnt=1,
              extent=(-xl, xl, -yl, yl))
    b, sd = ba_moments(diff_.to_numpy(), df["stay_id"].to_numpy())
    for y, ls in ((b, "-"), (b - 1.96 * sd, "--"), (b + 1.96 * sd, "--")):
        ax.axhline(y, color="#b03a2e", ls=ls, lw=1)
    ax.axhline(0, color="grey", lw=0.6)
    ax.set_xlim(-xl, xl)
    ax.set_ylim(-yl, yl)
    ax.set_title(title, fontsize=11, loc="left")
    ax.set_xlabel("Mean of weight change and fluid balance (kg)")
    ax.set_ylabel("Weight change − fluid balance (kg)")
    ax.text(0.02, 0.03, f"n = {len(df):,}; {100 * (~inside).mean():.1f}% outside axes\n"
                        f"bias {b:+.2f}, LoA {b - 1.96 * sd:+.1f} to {b + 1.96 * sd:+.1f} kg",
            transform=ax.transAxes, fontsize=8.5, va="bottom")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "layer1_bland_altman.png"), dpi=200)
print("已写入 layer1_cum_day0_sensitivity.csv 和 layer1_bland_altman.png")
