"""方向F：入科体重测量误差的校正（MIMIC-IV 与 eICU）。

问题：两种液体过负荷暴露都以入科体重 A 为基线 / 分母
  体重定义  X_A  = 100 × (第 3 天体重 − A) / A
  出入量定义 IO_A = 100 × 0–72h 净平衡 / A
而 A 有大量误差。以第 0 天首次实测体重 W0 作为参照（内部验证子样本：第 3 天被称重且第 0 天也被称重的患者），
目标暴露为
  X*  = 100 × (第 3 天体重 − W0) / W0
  IO* = 100 × 0–72h 净平衡 / W0

方法
  0. 误差特征：A − W0 的分布；误差是否与结局 / 严重度相关（非差异性假设的检验）
  1. 回归校准（主分析）：在验证子样本中拟合 E[X* | X_A, IO_A, Z]，对全部被称重者（W）预测，
     再用预测暴露拟合结局模型；整个两步过程以患者 bootstrap 求 CI（200 次）
  2. SIMEX（敏感性）：假设 A 有经典加性误差 A = W + U，U ~ N(0, σ²)；
     σ 分别取 A − W0 的稳健 SD（MAD × 1.4826，排除粗大误差）和普通 SD；
     λ ∈ {0.5, 1, 1.5, 2}，每个 λ 模拟 30 次，二次外推到 λ = −1
结局：28 天死亡（eICU 为 28 天内院内死亡）；暴露均按每增加 5% 报告 OR。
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
os.makedirs(OUT, exist_ok=True)
RNG = np.random.default_rng(20261109)
N_BOOT, N_SIMEX = 200, 30
LAMBDAS = np.array([0.0, 0.5, 1.0, 1.5, 2.0])


def connect(db):
    return psycopg2.connect(dbname=db)


# ---------------------------------------------------------------- 数据
def load_mimic():
    d = pd.read_sql("""
        SELECT l.*, w0.wt_kg AS wt0
        FROM fluidf.lm_cov l
        LEFT JOIN fluidf.wt_events w0 ON w0.stay_id = l.stay_id AND w0.icu_day = 0
    """, connect("mimiciv31"))
    d["id"] = d["stay_id"]
    d["male"] = (d["gender"] == "M").astype(int)
    d["sev"] = d["sofa_d1"]
    d["sepsis"] = d["sepsis3"]
    d["unit_raw"] = d["first_careunit"]
    d["hosp"] = "1"
    cov = ("age + male + sev + charlson + sepsis + vent72 + vaso72 + crrt72 + loop72 + surgical + C(unit)"
           " + lactate_max + lactate_max_miss + creatinine_max + albumin_min + albumin_min_miss + bmi + bmi_miss")
    return d, cov, ["charlson"]


def load_eicu():
    d = pd.read_sql("SELECT * FROM fluidf.lm_cov", connect("eicu"))
    d["id"] = d["patientunitstayid"]
    d["male"] = (d["gender"] == "Male").astype(int)
    d["sev"] = d["apache"]
    d["unit_raw"] = d["unittype"]
    d["hosp"] = d["hospitalid"].astype(str)
    cov = ("age + male + sev + sev_miss + sepsis + vent72 + vaso72 + crrt72 + loop72 + surgical + C(unit)"
           " + lactate_max + lactate_max_miss + creatinine_max + albumin_min + albumin_min_miss + bmi + bmi_miss + C(hosp)")
    return d, cov, []


def prepare(d, extra_fill, n_units):
    d = d[~(d["no_input72"].fillna(True) | d["no_output72"].fillna(True))].copy()
    d["death"] = d["death_28d"].astype(int)
    for b in ("sepsis", "vent72", "vaso72", "crrt72", "loop72", "surgical"):
        d[b] = d[b].fillna(False).astype(int)
    # ICU 类型类别数与 landmark 模型一致：MIMIC 前 6 类、eICU 前 5 类，其余归为 Other
    top = d["unit_raw"].value_counts().index[:n_units]
    d["unit"] = np.where(d["unit_raw"].isin(top), d["unit_raw"], "Other")
    for c in ["sev", "lactate_max", "creatinine_max", "albumin_min", "bmi", "age"] + extra_fill:
        d[c + "_miss"] = d[c].isna().astype(int)
        d[c] = d[c].fillna(d[c].median())
    d["lactate_max"] = d["lactate_max"].clip(upper=15)
    d["creatinine_max"] = d["creatinine_max"].clip(upper=10)
    d["bmi"] = d["bmi"].clip(15, 60)
    A = d["adm_wt_kg"]
    d["X_A"] = 100 * (d["wt_d3"] - A) / A
    d["IO_A"] = 100 * d["net72_ml"] / (A * 1000)
    d["X_T"] = 100 * (d["wt_d3"] - d["wt0"]) / d["wt0"]
    d["IO_T"] = 100 * d["net72_ml"] / (d["wt0"] * 1000)
    W = d[d["wt_d3"].notna() & (d["X_A"].abs() <= 25)].copy()
    W["valid"] = W["wt0"].notna() & (W["X_T"].abs() <= 25)
    return W


# ---------------------------------------------------------------- 模型
def fit_or(df, expo, cov, cluster):
    m = smf.glm(f"death ~ {expo} + {cov}", df, family=sm.families.Binomial())
    r = m.fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(df["hosp"])[0]}) if cluster else m.fit()
    return r.params[expo], r.bse[expo]


def calib_predict(W, target, cov_calib):
    """回归校准：在验证子样本中拟合 target ~ X_A + IO_A + Z，返回对全部 W 的预测值。"""
    v = W[W["valid"]]
    cal = smf.ols(f"{target} ~ X_A + IO_A + {cov_calib}", v).fit()
    pred = cal.predict(W)
    # 验证子样本中保留真实值（Spiegelman 等的"有效回归校准"简化版：已测得者用真值）
    pred[W["valid"]] = W.loc[W["valid"], target]
    return pred, cal


def regression_calibration(W, cov, cluster, label):
    cov_calib = cov.replace(" + C(hosp)", "")
    rows = []
    for expo_naive, target in (("X_A", "X_T"), ("IO_A", "IO_T")):
        pred, cal = calib_predict(W, target, cov_calib)
        Wc = W.assign(x=pred / 5)
        b_rc, _ = fit_or(Wc, "x", cov, False)
        b_nv, se_nv = fit_or(W.assign(x=W[expo_naive] / 5), "x", cov, cluster)
        b_val, se_val = fit_or(W[W["valid"]].assign(x=W.loc[W["valid"], target] / 5), "x", cov, cluster)
        b_val_nv, se_val_nv = fit_or(W[W["valid"]].assign(x=W.loc[W["valid"], expo_naive] / 5), "x", cov, cluster)
        bs = []
        ids = W["id"].unique()
        by = W.groupby("id").indices
        for _ in range(N_BOOT):
            pick = RNG.choice(ids, size=len(ids), replace=True)
            s = W.iloc[np.concatenate([by[i] for i in pick])].reset_index(drop=True)
            try:
                p, _ = calib_predict(s, target, cov_calib)
                bs.append(fit_or(s.assign(x=p / 5), "x", cov, False)[0])
            except Exception:
                continue
        lo, hi = np.percentile(bs, [2.5, 97.5])
        name = "体重定义" if expo_naive == "X_A" else "出入量定义"
        rows += [
            {"db": label, "exposure": name, "method": "naive（入科体重，全部 W）", "n": len(W),
             "OR": np.exp(b_nv), "lo": np.exp(b_nv - 1.96 * se_nv), "hi": np.exp(b_nv + 1.96 * se_nv)},
            {"db": label, "exposure": name, "method": "naive（入科体重，验证子样本）", "n": int(W["valid"].sum()),
             "OR": np.exp(b_val_nv), "lo": np.exp(b_val_nv - 1.96 * se_val_nv), "hi": np.exp(b_val_nv + 1.96 * se_val_nv)},
            {"db": label, "exposure": name, "method": "参照（第0天实测体重，验证子样本）", "n": int(W["valid"].sum()),
             "OR": np.exp(b_val), "lo": np.exp(b_val - 1.96 * se_val), "hi": np.exp(b_val + 1.96 * se_val)},
            {"db": label, "exposure": name, "method": "回归校准（全部 W，bootstrap CI）", "n": len(W),
             "OR": np.exp(b_rc), "lo": np.exp(lo), "hi": np.exp(hi),
             "note": f"校准模型 R² {cal.rsquared:.2f}；X_A 系数 {cal.params['X_A']:.2f}"},
        ]
    return rows


def simex(W, cov, cluster, label, sigma, sigma_name):
    """经典加性误差 SIMEX：对入科体重加噪声，外推 λ = −1。"""
    rows = []
    for expo, make in (("体重定义", lambda A: 100 * (W["wt_d3"] - A) / A),
                       ("出入量定义", lambda A: 100 * W["net72_ml"] / (A * 1000))):
        means = []
        for lam in LAMBDAS:
            reps = 1 if lam == 0 else N_SIMEX
            bb = []
            for _ in range(reps):
                A = W["adm_wt_kg"] + np.sqrt(lam) * sigma * RNG.standard_normal(len(W))
                A = A.clip(lower=30)
                x = make(A)
                ok = x.abs() <= 25 if expo == "体重定义" else np.ones(len(W), bool)
                bb.append(fit_or(W[ok].assign(x=x[ok] / 5), "x", cov, False)[0])
            means.append(np.mean(bb))
        coef = np.polyfit(LAMBDAS, means, 2)
        b_simex = np.polyval(coef, -1.0)
        rows.append({"db": label, "exposure": expo, "method": f"SIMEX（σ = {sigma:.2f} kg，{sigma_name}）",
                     "n": len(W), "OR": np.exp(b_simex), "lo": np.nan, "hi": np.nan,
                     "note": "λ 路径 OR: " + ", ".join(f"{l:.1f}→{np.exp(m):.3f}" for l, m in zip(LAMBDAS, means))})
    return rows


# ---------------------------------------------------------------- 主流程
all_rows, err_rows = [], []
for label, loader, cluster, n_units in (("MIMIC-IV", load_mimic, False, 6), ("eICU", load_eicu, True, 5)):
    d, cov, extra = loader()
    W = prepare(d, extra, n_units)
    v = W[W["valid"]]
    e = v["adm_wt_kg"] - v["wt0"]
    mad_sd = 1.4826 * np.median(np.abs(e - np.median(e)))
    err = {
        "db": label, "n_W": len(W), "n_valid": len(v),
        "mean_A_minus_W0": e.mean(), "sd": e.std(), "robust_sd": mad_sd,
        "pct_gt5kg": 100 * (e.abs() > 5).mean(),
        "mean_err_died": e[v["death"] == 1].mean(), "mean_err_survived": e[v["death"] == 0].mean(),
        "abs_err_died": e[v["death"] == 1].abs().mean(), "abs_err_survived": e[v["death"] == 0].abs().mean(),
        "corr_abs_err_sev": np.corrcoef(e.abs(), v["sev"])[0, 1],
    }
    # 误差是否与结局相关（非差异性检验）：死亡 ~ |误差| + 协变量
    b, se = fit_or(v.assign(x=e.abs() / 5), "x", cov, cluster)
    err["OR_death_per_5kg_abs_error"] = np.exp(b)
    err["OR_death_ci"] = f"{np.exp(b - 1.96 * se):.2f}–{np.exp(b + 1.96 * se):.2f}"
    err_rows.append(err)
    print(f"\n==== {label} ====\n被称重者 W = {len(W):,}，验证子样本（第 0 天也被称重）= {len(v):,}")
    print(f"误差 A − W0：均值 {e.mean():+.2f} kg，SD {e.std():.2f}，稳健 SD {mad_sd:.2f}，|误差|>5 kg {err['pct_gt5kg']:.1f}%；"
          f"死亡 vs 存活 |误差| {err['abs_err_died']:.2f} vs {err['abs_err_survived']:.2f} kg；"
          f"校正后每 5 kg |误差| 的死亡 OR {err['OR_death_per_5kg_abs_error']:.2f}（{err['OR_death_ci']}）", flush=True)

    rows = regression_calibration(W, cov, cluster, label)
    rows += simex(W, cov, cluster, label, mad_sd, "稳健 SD")
    rows += simex(W, cov, cluster, label, e.std(), "普通 SD")
    for r in rows:
        ci = "" if np.isnan(r["lo"]) else f"（{r['lo']:.2f}–{r['hi']:.2f}）"
        print(f"  {r['exposure']:<6} {r['method']:<34} n={r['n']:>6,}  OR/5% {r['OR']:.3f}{ci}  {r.get('note', '')}", flush=True)
    all_rows += rows

pd.DataFrame(err_rows).to_csv(os.path.join(OUT, "admission_weight_error.csv"), index=False, encoding="utf-8-sig")
pd.DataFrame(all_rows).to_csv(os.path.join(OUT, "error_correction_results.csv"), index=False, encoding="utf-8-sig")
print("\n结果已写入", OUT)
