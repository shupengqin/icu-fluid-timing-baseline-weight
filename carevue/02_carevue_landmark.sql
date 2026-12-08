-- =====================================================================
-- MIMIC-III CareVue（2001–2008）第 3 天 landmark 队列：用于入院体重误差校正的外部验证
-- 关键点：CareVue 中入院体重（762）与第 0 天每日体重（763）的记录时间间隔中位数为 0 h，
--         两者之差不含入科后补液，是"纯"测量误差。
-- 口径与 MIMIC-IV / eICU 主分析一致：
--   成人、每人首次 ICU、仅 CareVue 来源、ICU 住院 ≥ 72 h、72 h 时存活
--   出入量按记录汇总：入量 = inputevents_cv 中 mL 记录；出量 = outputevents 全部
--   （CareVue 中 CRRT 超滤记在 outputevents，如 40286 Ultrafiltrate，已包含在出量中）
--   体重：30–250 kg；每个 ICU 日取当天第一条每日体重（763）
-- =====================================================================

CREATE SCHEMA IF NOT EXISTS fluidf;

DROP TABLE IF EXISTS fluidf.cv_cohort;
CREATE TABLE fluidf.cv_cohort AS
SELECT i.subject_id, i.hadm_id, i.icustay_id, i.intime, i.outtime, i.first_careunit,
       EXTRACT(EPOCH FROM (i.outtime - i.intime)) / 3600.0 AS los_h,
       EXTRACT(EPOCH FROM (i.intime - p.dob)) / (365.25 * 86400) AS age_raw,
       p.gender, p.dod
FROM (SELECT *, ROW_NUMBER() OVER (PARTITION BY subject_id ORDER BY intime) rn FROM mimiciii.icustays) i
JOIN mimiciii.patients p USING (subject_id)
WHERE i.rn = 1 AND i.dbsource = 'carevue'
  AND EXTRACT(EPOCH FROM (i.intime - p.dob)) / (365.25 * 86400) >= 18;
CREATE INDEX ON fluidf.cv_cohort (icustay_id);

DROP TABLE IF EXISTS fluidf.cv_wt;
CREATE TABLE fluidf.cv_wt AS
SELECT DISTINCT ON (c.icustay_id, FLOOR(EXTRACT(EPOCH FROM (ce.charttime - c.intime)) / 86400))
       c.icustay_id, ce.charttime, ce.valuenum AS kg,
       FLOOR(EXTRACT(EPOCH FROM (ce.charttime - c.intime)) / 86400)::int AS icu_day
FROM fluidf.cv_cohort c JOIN mimiciii.chartevents ce ON ce.icustay_id = c.icustay_id
WHERE ce.itemid = 763 AND ce.valuenum BETWEEN 30 AND 250
  AND ce.charttime BETWEEN c.intime AND c.outtime
ORDER BY c.icustay_id, FLOOR(EXTRACT(EPOCH FROM (ce.charttime - c.intime)) / 86400), ce.charttime;

DROP TABLE IF EXISTS fluidf.cv_aw;
CREATE TABLE fluidf.cv_aw AS
SELECT DISTINCT ON (c.icustay_id) c.icustay_id, ce.charttime, ce.valuenum AS adm_wt
FROM fluidf.cv_cohort c JOIN mimiciii.chartevents ce ON ce.icustay_id = c.icustay_id
WHERE ce.itemid = 762 AND ce.valuenum BETWEEN 30 AND 250
  AND ce.charttime <= c.intime + INTERVAL '24 hours'
ORDER BY c.icustay_id, ce.charttime;

-- 0–72 h 出入量
DROP TABLE IF EXISTS fluidf.cv_io72;
CREATE TABLE fluidf.cv_io72 AS
WITH i AS (
  SELECT c.icustay_id, SUM(ie.amount) AS in_ml, COUNT(*) AS n_in
  FROM fluidf.cv_cohort c JOIN mimiciii.inputevents_cv ie ON ie.icustay_id = c.icustay_id
  WHERE LOWER(ie.amountuom) = 'ml' AND ie.amount IS NOT NULL
    AND ie.charttime > c.intime AND ie.charttime <= c.intime + INTERVAL '72 hours'
  GROUP BY 1
),
o AS (
  SELECT c.icustay_id, SUM(oe.value) AS out_ml, COUNT(*) AS n_out
  FROM fluidf.cv_cohort c JOIN mimiciii.outputevents oe ON oe.icustay_id = c.icustay_id
  WHERE oe.value IS NOT NULL
    AND oe.charttime > c.intime AND oe.charttime <= c.intime + INTERVAL '72 hours'
  GROUP BY 1
)
SELECT c.icustay_id, COALESCE(i.in_ml, 0) AS in_ml, COALESCE(o.out_ml, 0) AS out_ml,
       COALESCE(i.in_ml, 0) - COALESCE(o.out_ml, 0) AS net_ml,
       (i.icustay_id IS NULL) AS no_input, (o.icustay_id IS NULL) AS no_output
FROM fluidf.cv_cohort c LEFT JOIN i USING (icustay_id) LEFT JOIN o USING (icustay_id);

-- landmark 数据集
DROP TABLE IF EXISTS fluidf.cv_lm;
CREATE TABLE fluidf.cv_lm AS
SELECT c.icustay_id, c.hadm_id, c.first_careunit, LEAST(c.age_raw, 91.4) AS age, c.gender,
       a.adm_wt, w0.kg AS wt0, EXTRACT(EPOCH FROM (w0.charttime - a.charttime)) / 3600.0 AS gap_h,
       w3.kg AS wt_d3,
       io.net_ml AS net72_ml, io.no_input, io.no_output,
       s.sofa, e.elixhauser_vanwalraven AS elix, (an.angus = 1) AS sepsis,
       EXISTS (SELECT 1 FROM mimiciii_derived.ventilation_durations v
                 WHERE v.icustay_id = c.icustay_id AND v.starttime < c.intime + INTERVAL '72 hours') AS vent72,
       EXISTS (SELECT 1 FROM mimiciii_derived.vasopressor_durations v
                 WHERE v.icustay_id = c.icustay_id AND v.starttime < c.intime + INTERVAL '72 hours') AS vaso72,
       EXISTS (SELECT 1 FROM mimiciii_derived.crrt_durations v
                 WHERE v.icustay_id = c.icustay_id AND v.starttime < c.intime + INTERVAL '72 hours') AS crrt72,
       lb.lactate_max, lb.creatinine_max, lb.albumin_min, h.height,
       (c.dod IS NOT NULL AND c.dod <= c.intime + INTERVAL '28 days') AS death_28d
FROM fluidf.cv_cohort c
JOIN fluidf.cv_aw a ON a.icustay_id = c.icustay_id
JOIN fluidf.cv_io72 io ON io.icustay_id = c.icustay_id
LEFT JOIN fluidf.cv_wt w0 ON w0.icustay_id = c.icustay_id AND w0.icu_day = 0
LEFT JOIN fluidf.cv_wt w3 ON w3.icustay_id = c.icustay_id AND w3.icu_day = 2
LEFT JOIN mimiciii_derived.sofa s ON s.icustay_id = c.icustay_id
LEFT JOIN mimiciii_derived.elixhauser_score_quan e ON e.hadm_id = c.hadm_id
LEFT JOIN mimiciii_derived.angus an ON an.hadm_id = c.hadm_id
LEFT JOIN mimiciii_derived.labs_first_day lb ON lb.icustay_id = c.icustay_id
LEFT JOIN mimiciii_derived.height_first_day h ON h.icustay_id = c.icustay_id
WHERE c.los_h >= 72
  AND (c.dod IS NULL OR c.dod > c.intime + INTERVAL '72 hours');

SELECT COUNT(*) AS n_landmark,
       COUNT(*) FILTER (WHERE NOT (no_input OR no_output)) AS n_complete_io,
       COUNT(*) FILTER (WHERE wt_d3 IS NOT NULL AND NOT (no_input OR no_output)) AS n_weighed_d3,
       COUNT(*) FILTER (WHERE wt_d3 IS NOT NULL AND wt0 IS NOT NULL AND NOT (no_input OR no_output)) AS n_validation,
       ROUND(100.0 * AVG(death_28d::int), 1) AS mort28,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY gap_h)::numeric, 2) AS med_gap_h_adm_vs_d0
FROM fluidf.cv_lm;
