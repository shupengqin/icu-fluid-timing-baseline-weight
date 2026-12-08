"""复现黄锐等 (中华危重病急救医学 2023;35:1182-1187)，并检验结论对体重分母与出入量口径的敏感性。

原文：每日液体平衡 = (入量 L − 出量 L) / 入院体重 kg，CFB = 逐日累加 (%)；
      分组 <0% / 0–10%（参照）/ >10%；第 1–7 天分别做多因素 logistic（院内死亡），
      校正年龄、性别、种族、SOFA、SAPS II、合并症、有创通气、RRT、血管活性药。
口径：
  V1 原文复现：inputevents mL 入量 + outputevents 出量，入院体重
  V2 同 V1，但分母换成第 0 天首次实测每日体重（仅有实测体重者）
  V3 校正出入量（ingredient Water 入量；出量扣 GU 冲洗、不计 TF residual；加 CRRT 净脱水），入院体重
  V4 校正出入量 + 实测体重
V1 与 V2/V4 的比较在同一批患者（有实测体重者）中进行。
"""
import os
import warnings

import numpy as np
import pandas as pd
import psycopg2
import statsmodels.api as sm
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
conn = psycopg2.connect(dbname="mimiciv31")

coh = pd.read_sql("SELECT * FROM fluidf.rep_cohort", conn)
day = pd.read_sql("SELECT * FROM fluidf.rep_daily", conn)
cov = pd.read_sql("SELECT * FROM fluidf.rep_cov", conn)

# ---------------------------------------------------------------- 纳入排除（原文图 1）
flow = {"Sepsis-3 within 24 h, first ICU stay, adult (2008–2019)": len(coh)}
coh = coh[coh["los_h"] >= 48]
flow["ICU stay ≥ 2 d"] = len(coh)
coh = coh[coh["adm_wt"].between(30, 300)]
flow["With admission weight"] = len(coh)
d12 = day[day["day"] <= 2].groupby("stay_id").agg(
    any_in=("in_orig_ml", lambda s: s.notna().all()), any_out=("out_orig_ml", lambda s: s.notna().all()))
ok = d12[d12["any_in"] & d12["any_out"]].index
coh = coh[coh["stay_id"].isin(ok)]
flow["With daily intake and output on days 1–2 (final cohort)"] = len(coh)
for k, v in flow.items():
    print(f"{k:<62} {v:>7,}")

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
print(f"\n院内死亡 {df['death'].sum():,}（{100 * df['death'].mean():.1f}%）；年龄 {df['age'].mean():.1f}±{df['age'].std():.1f}；"
      f"入院体重 存活 {df.loc[df.death == 0, 'adm_wt'].mean():.1f} / 死亡 {df.loc[df.death == 1, 'adm_wt'].mean():.1f} kg；"
      f"有第 0 天实测体重 {df['wt_d0_measured'].notna().sum():,} 人")
COV = ("age + male + C(race3) + sofa + sapsii + chf + copd + renal_disease + liver_disease + diabetes + tumor"
       " + mv + rrt + vaso")

# ---------------------------------------------------------------- 每日平衡与 CFB
day = day[day["stay_id"].isin(df["stay_id"])].sort_values(["stay_id", "day"]).copy()
day["valid"] = day["hours"] >= 8
# 一旦某天无效（< 8 h），之后各天也不再有数据
day["valid"] = day.groupby("stay_id")["valid"].cummin()
day = day[day["valid"]].copy()
scale = 24 / day["hours"].clip(upper=24)
day["bal_orig_l"] = (day["in_orig_ml"].fillna(0) - day["out_orig_ml"].fillna(0)) * scale / 1000
day["bal_corr_l"] = (day["in_corr_ml"].fillna(0) - day["out_corr_ml"].fillna(0) - day["crrt_ml"]) * scale / 1000
day["cum_orig_l"] = day.groupby("stay_id")["bal_orig_l"].cumsum()
day["cum_corr_l"] = day.groupby("stay_id")["bal_corr_l"].cumsum()
day = day.merge(df[["stay_id", "adm_wt", "wt_d0_measured"]], on="stay_id")
day["cfb_V1"] = 100 * day["cum_orig_l"] / day["adm_wt"]
day["cfb_V2"] = 100 * day["cum_orig_l"] / day["wt_d0_measured"]
day["cfb_V3"] = 100 * day["cum_corr_l"] / day["adm_wt"]
day["cfb_V4"] = 100 * day["cum_corr_l"] / day["wt_d0_measured"]


def grp(x):
    return pd.Series(np.select([x < 0, x > 10], ["negative", "overload"], "balance"), index=x.index).where(x.notna())


for v in ("V1", "V2", "V3", "V4"):
    day[f"g_{v}"] = grp(day[f"cfb_{v}"])


def fit(sub, gcol):
    s = sub.dropna(subset=[gcol]).merge(df, on="stay_id", suffixes=("", "_c"))
    m = smf.glm(f"death ~ C({gcol}, Treatment('balance')) + {COV}", s, family=sm.families.Binomial()).fit()
    out = {"n": len(s), "deaths": int(s["death"].sum())}
    for g in ("overload", "negative"):
        t = f"C({gcol}, Treatment('balance'))[T.{g}]"
        b, se = m.params[t], m.bse[t]
        out[f"{g}_OR"], out[f"{g}_lo"], out[f"{g}_hi"] = np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)
        out[f"{g}_pct"] = 100 * (s[gcol] == g).mean()
    return out


paper = {1: (0.74, 1.19), 2: (1.02, 0.91), 3: (1.70, 0.82), 4: (1.93, 0.77), 5: (2.18, 0.76), 6: (2.47, 0.79), 7: (2.66, 0.83)}
rows = []
print("\n== 主复现（V1，全部纳入者）与原文对照：液体超负荷 vs 液体平衡 的 OR ==")
for k in range(1, 8):
    sub = day[day["day"] == k]
    for v, label, mask in (("V1", "V1 原文口径（全部）", np.ones(len(sub), bool)),
                           ("V3", "V3 校正出入量（全部）", np.ones(len(sub), bool)),
                           ("V1", "V1 原文口径（有实测体重者）", sub["wt_d0_measured"].notna()),
                           ("V2", "V2 原文出入量 + 实测体重", sub["wt_d0_measured"].notna()),
                           ("V4", "V4 校正出入量 + 实测体重", sub["wt_d0_measured"].notna())):
        res = fit(sub[mask], f"g_{v}")
        res.update({"day": k, "analysis": label, "paper_overload_OR": paper[k][0], "paper_negative_OR": paper[k][1]})
        rows.append(res)
    r1 = [x for x in rows if x["day"] == k and x["analysis"].startswith("V1 原文口径（全部")][0]
    print(f"第 {k} 天  n={r1['n']:>6,}  超负荷 {r1['overload_pct']:4.1f}%  OR {r1['overload_OR']:.2f} ({r1['overload_lo']:.2f}–{r1['overload_hi']:.2f})"
          f"  [原文 {paper[k][0]:.2f}]   负平衡 OR {r1['negative_OR']:.2f} [原文 {paper[k][1]:.2f}]")

res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "replication_or_by_day.csv"), index=False, encoding="utf-8-sig")

print("\n== 各口径的超负荷 OR（第 1–7 天） ==")
piv = res.pivot(index="analysis", columns="day", values="overload_OR").round(2)
print(piv.to_string())

# ---------------------------------------------------------------- 重新分组比例
print("\n== 重新分组：与原文口径（V1）分组不同的患者比例 ==")
recl = []
for k in range(1, 8):
    sub = day[(day["day"] == k)]
    m = sub["wt_d0_measured"].notna()
    r12 = 100 * (sub.loc[m, "g_V1"] != sub.loc[m, "g_V2"]).mean()
    r13 = 100 * (sub["g_V1"] != sub["g_V3"]).mean()
    r14 = 100 * (sub.loc[m, "g_V1"] != sub.loc[m, "g_V4"]).mean()
    o1, o2 = (sub.loc[m, "g_V1"] == "overload"), (sub.loc[m, "g_V2"] == "overload")
    recl.append({"day": k, "V1_vs_V2_pct": r12, "V1_vs_V3_pct": r13, "V1_vs_V4_pct": r14,
                 "overload_V1_only": int((o1 & ~o2).sum()), "overload_V2_only": int((~o1 & o2).sum()),
                 "overload_both": int((o1 & o2).sum())})
    print(f"第 {k} 天：换实测体重 {r12:4.1f}%；换校正出入量 {r13:4.1f}%；两者都换 {r14:4.1f}%；"
          f"超负荷组 仅V1 {recl[-1]['overload_V1_only']} / 仅V2 {recl[-1]['overload_V2_only']} / 两者 {recl[-1]['overload_both']}")
pd.DataFrame(recl).to_csv(os.path.join(OUT, "replication_reclassification.csv"), index=False, encoding="utf-8-sig")
pd.Series(flow).to_csv(os.path.join(OUT, "replication_flow.csv"), header=["n"], encoding="utf-8-sig")
