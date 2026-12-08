-- =====================================================================
-- 复现：黄锐等. 脓毒症患者液体平衡与预后的时间相关性——基于 MIMIC-IV 数据库的队列研究.
--       中华危重病急救医学 2023;35(11):1182-1187. doi:10.3760/cma.j.cn121430-20230807-00591
-- 原文方法（按原文 1.1–1.4 节）：
--   MIMIC-IV 2.0（2008–2019）；入 ICU 24 h 内符合 Sepsis-3；年龄 ≥18；ICU 住院 ≥2 d；仅首次 ICU；
--   排除缺失入院体重、缺失每日出入量
--   每日液体平衡 = (每日入量 L − 每日出量 L) / 入院体重 kg；CFB = 逐日累加（×100 记为 %）
--   7 d 内死亡或转出：最后 1 d 不足 8 h 剔除，≥8 h 按每小时值 ×24 外推
-- 本地为 MIMIC-IV 3.1：用 anchor_year_group 排除 2020–2022 年患者以近似 2.0 的时间范围
-- 两套出入量：
--   orig  原文常用口径：inputevents 中单位为 mL 的入量；outputevents 全部出量
--   corr  校正口径：ingredientevents 的 Water（每条输入的总体积，含以 mg 记录的泵入药物载液）；
--         outputevents（GU 冲洗入量记负、TF Residual 不计）+ CRRT 净脱水（226457，缺失时 224191）
-- 依赖：layer1/01_build_pairs.sql 生成的 fluidf.crrt_hourly、fluidf.wt_events
-- =====================================================================

-- ---------- 队列 ----------
DROP TABLE IF EXISTS fluidf.rep_cohort;
CREATE TABLE fluidf.rep_cohort AS
WITH first_stay AS (
  SELECT i.*, ROW_NUMBER() OVER (PARTITION BY i.subject_id ORDER BY i.intime) AS rn
  FROM mimiciv_icu.icustays i
)
SELECT f.subject_id, f.hadm_id, f.stay_id, f.intime, f.outtime,
       EXTRACT(EPOCH FROM (f.outtime - f.intime)) / 3600.0 AS los_h,
       a.age, p.gender, adm.race, adm.hospital_expire_flag,
       COALESCE(w.weight_admit, w.weight) AS adm_wt,
       w0.wt_kg AS wt_d0_measured
FROM first_stay f
JOIN mimiciv_hosp.patients p ON p.subject_id = f.subject_id
JOIN mimiciv_hosp.admissions adm ON adm.hadm_id = f.hadm_id
JOIN mimiciv_derived.age a ON a.hadm_id = f.hadm_id
JOIN mimiciv_derived.sepsis3 s ON s.stay_id = f.stay_id
LEFT JOIN mimiciv_derived.first_day_weight w ON w.stay_id = f.stay_id
LEFT JOIN fluidf.wt_events w0 ON w0.stay_id = f.stay_id AND w0.icu_day = 0
WHERE f.rn = 1
  AND p.anchor_year_group <> '2020 - 2022'
  AND s.sepsis3
  AND s.sofa_time <= f.intime + INTERVAL '24 hours'
  AND a.age >= 18;
CREATE INDEX ON fluidf.rep_cohort (stay_id);

-- 流程计数
SELECT COUNT(*) AS n_sepsis_first_stay,
       COUNT(*) FILTER (WHERE los_h < 48) AS n_los_lt_2d,
       COUNT(*) FILTER (WHERE los_h >= 48 AND NOT (adm_wt BETWEEN 30 AND 300)) AS n_missing_weight,
       COUNT(*) FILTER (WHERE los_h >= 48 AND adm_wt IS NULL) AS n_weight_null
FROM fluidf.rep_cohort;

-- ---------- ICU 日 1–7（day k = [intime + (k−1)·24h, intime + k·24h)），记录实际覆盖小时数 ----------
DROP TABLE IF EXISTS fluidf.rep_days;
CREATE TABLE fluidf.rep_days AS
SELECT c.stay_id, gs.k AS day,
       c.intime + (gs.k - 1) * INTERVAL '24 hours' AS d_start,
       LEAST(c.intime + gs.k * INTERVAL '24 hours', c.outtime) AS d_end,
       EXTRACT(EPOCH FROM (LEAST(c.intime + gs.k * INTERVAL '24 hours', c.outtime)
                           - (c.intime + (gs.k - 1) * INTERVAL '24 hours'))) / 3600.0 AS hours
FROM fluidf.rep_cohort c
CROSS JOIN LATERAL generate_series(1, 7) AS gs(k)
WHERE c.los_h >= 48
  AND c.intime + (gs.k - 1) * INTERVAL '24 hours' < c.outtime;
CREATE INDEX ON fluidf.rep_days (stay_id);

-- 入量（原文口径）：inputevents 中 mL，按时间重叠比例分摊
DROP TABLE IF EXISTS fluidf.rep_in_orig;
CREATE TABLE fluidf.rep_in_orig AS
SELECT d.stay_id, d.day,
       SUM(CASE WHEN ie.endtime <= ie.starttime
                  THEN CASE WHEN ie.starttime >= d.d_start AND ie.starttime < d.d_end THEN ie.amount ELSE 0 END
                ELSE ie.amount * GREATEST(0, EXTRACT(EPOCH FROM (LEAST(ie.endtime, d.d_end) - GREATEST(ie.starttime, d.d_start))))
                     / EXTRACT(EPOCH FROM (ie.endtime - ie.starttime)) END) AS in_ml
FROM fluidf.rep_days d
JOIN mimiciv_icu.inputevents ie
  ON ie.stay_id = d.stay_id AND ie.starttime < d.d_end AND ie.endtime >= d.d_start
WHERE LOWER(ie.amountuom) = 'ml'
GROUP BY 1, 2;

-- 入量（校正口径）：ingredientevents Water
DROP TABLE IF EXISTS fluidf.rep_in_corr;
CREATE TABLE fluidf.rep_in_corr AS
WITH water AS (SELECT itemid FROM mimiciv_icu.d_items WHERE label = 'Water' AND linksto = 'ingredientevents')
SELECT d.stay_id, d.day,
       SUM(CASE WHEN g.endtime <= g.starttime
                  THEN CASE WHEN g.starttime >= d.d_start AND g.starttime < d.d_end THEN g.amount ELSE 0 END
                ELSE g.amount * GREATEST(0, EXTRACT(EPOCH FROM (LEAST(g.endtime, d.d_end) - GREATEST(g.starttime, d.d_start))))
                     / EXTRACT(EPOCH FROM (g.endtime - g.starttime)) END) AS in_ml
FROM fluidf.rep_days d
JOIN mimiciv_icu.ingredientevents g
  ON g.stay_id = d.stay_id AND g.starttime < d.d_end AND g.endtime >= d.d_start
WHERE g.itemid IN (SELECT itemid FROM water) AND LOWER(g.amountuom) = 'ml'
GROUP BY 1, 2;

-- 出量：原文口径（全部 outputevents）与校正口径（GU 冲洗入量记负、TF Residual 不计）
DROP TABLE IF EXISTS fluidf.rep_out;
CREATE TABLE fluidf.rep_out AS
SELECT d.stay_id, d.day,
       SUM(oe.value) AS out_orig_ml,
       SUM(CASE WHEN oe.itemid = 227488 THEN -oe.value WHEN oe.itemid = 227510 THEN 0 ELSE oe.value END) AS out_corr_ml
FROM fluidf.rep_days d
JOIN mimiciv_icu.outputevents oe
  ON oe.stay_id = d.stay_id AND oe.charttime >= d.d_start AND oe.charttime < d.d_end
WHERE oe.value IS NOT NULL
GROUP BY 1, 2;

-- CRRT 净脱水（复用 fluidf.crrt_hourly；只覆盖主研究队列，补上本队列中不在其中的患者）
DROP TABLE IF EXISTS fluidf.rep_crrt_hourly;
CREATE TABLE fluidf.rep_crrt_hourly AS
SELECT stay_id, date_trunc('hour', charttime) AS h,
       COALESCE(SUM(valuenum) FILTER (WHERE itemid = 226457), SUM(valuenum) FILTER (WHERE itemid = 224191)) AS uf_ml,
       MAX(charttime) AS charttime
FROM mimiciv_icu.chartevents
WHERE itemid IN (226457, 224191) AND valuenum IS NOT NULL
  AND stay_id IN (SELECT stay_id FROM fluidf.rep_cohort)
GROUP BY 1, 2;

DROP TABLE IF EXISTS fluidf.rep_crrt;
CREATE TABLE fluidf.rep_crrt AS
SELECT d.stay_id, d.day, SUM(ch.uf_ml) AS crrt_ml
FROM fluidf.rep_days d
JOIN fluidf.rep_crrt_hourly ch ON ch.stay_id = d.stay_id AND ch.charttime >= d.d_start AND ch.charttime < d.d_end
GROUP BY 1, 2;

DROP TABLE IF EXISTS fluidf.rep_daily;
CREATE TABLE fluidf.rep_daily AS
SELECT d.stay_id, d.day, d.hours,
       i1.in_ml AS in_orig_ml, i2.in_ml AS in_corr_ml,
       o.out_orig_ml, o.out_corr_ml, COALESCE(cr.crrt_ml, 0) AS crrt_ml
FROM fluidf.rep_days d
LEFT JOIN fluidf.rep_in_orig i1 USING (stay_id, day)
LEFT JOIN fluidf.rep_in_corr i2 USING (stay_id, day)
LEFT JOIN fluidf.rep_out o USING (stay_id, day)
LEFT JOIN fluidf.rep_crrt cr USING (stay_id, day);

-- ---------- 协变量（原文：年龄、性别、种族、SOFA、SAPS II、合并症、有创通气、RRT、血管活性药） ----------
DROP TABLE IF EXISTS fluidf.rep_cov;
CREATE TABLE fluidf.rep_cov AS
SELECT c.stay_id,
       fs.sofa, sp.sapsii,
       ch.congestive_heart_failure AS chf, ch.chronic_pulmonary_disease AS copd,
       ch.renal_disease, GREATEST(ch.mild_liver_disease, ch.severe_liver_disease) AS liver_disease,
       GREATEST(ch.diabetes_without_cc, ch.diabetes_with_cc) AS diabetes,
       GREATEST(ch.malignant_cancer, ch.metastatic_solid_tumor) AS tumor,
       EXISTS (SELECT 1 FROM mimiciv_derived.ventilation v WHERE v.stay_id = c.stay_id
                 AND v.ventilation_status IN ('InvasiveVent', 'Tracheostomy')) AS mv,
       (EXISTS (SELECT 1 FROM mimiciv_derived.rrt r WHERE r.stay_id = c.stay_id AND r.dialysis_active = 1)
        OR EXISTS (SELECT 1 FROM mimiciv_derived.crrt r WHERE r.stay_id = c.stay_id)) AS rrt,
       EXISTS (SELECT 1 FROM mimiciv_derived.vasoactive_agent va WHERE va.stay_id = c.stay_id) AS vaso
FROM fluidf.rep_cohort c
LEFT JOIN mimiciv_derived.first_day_sofa fs ON fs.stay_id = c.stay_id
LEFT JOIN mimiciv_derived.sapsii sp ON sp.stay_id = c.stay_id
LEFT JOIN mimiciv_derived.charlson ch ON ch.hadm_id = c.hadm_id
WHERE c.los_h >= 48;

SELECT COUNT(DISTINCT stay_id) AS n_stays_with_days,
       ROUND(100.0 * AVG((in_orig_ml IS NULL)::int), 1) AS pct_day_no_input_orig,
       ROUND(100.0 * AVG((out_orig_ml IS NULL)::int), 1) AS pct_day_no_output,
       ROUND(AVG(in_orig_ml)) AS mean_in_orig, ROUND(AVG(in_corr_ml)) AS mean_in_corr,
       ROUND(AVG(out_orig_ml)) AS mean_out, ROUND(AVG(crrt_ml)) AS mean_crrt
FROM fluidf.rep_daily WHERE day = 1;
