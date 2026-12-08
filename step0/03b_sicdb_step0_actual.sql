-- =====================================================================
-- SICdb 1.0.8 第0步（按实际数据结构改写，替代 03_sicdb_step0.sql 的假设版本）
-- 结构核对结论：
--   * offset / timeofstay 单位为秒；weightonadmission 单位为克
--   * d_references 中没有重复测量的体重变量 → 只有入科体重
--   * 出量：data_float_h 725 Urine(c)、726 GastricTube、2309–2321 引流、2022 CRRT Withdrawal
--   * 入量：medication（referencename = Fluid / Drug / Food，amount 单位见 referenceunit）
-- =====================================================================

-- S0. 单位核对
SELECT COUNT(*) AS n_cases, COUNT(DISTINCT patientid) AS n_patients,
       percentile_cont(0.5) WITHIN GROUP (ORDER BY timeofstay) / 3600.0 AS median_los_h,
       percentile_cont(0.5) WITHIN GROUP (ORDER BY weightonadmission) AS median_adm_weight_raw,
       COUNT(*) FILTER (WHERE weightonadmission IS NOT NULL) AS n_with_adm_weight
FROM sicdb.cases;

-- S1. 队列：每人首个病例，ICU LOS ≥ 48h
DROP TABLE IF EXISTS f0s_cohort;
CREATE TEMP TABLE f0s_cohort AS
SELECT caseid, patientid, timeofstay / 3600.0 AS los_h,
       weightonadmission / 1000.0 AS adm_wt_kg, hoursofcrrt, offsetofdeath
FROM (
  SELECT c.*, ROW_NUMBER() OVER (PARTITION BY patientid ORDER BY admissionyear, offsetafterfirstadmission, caseid) AS rn
  FROM sicdb.cases c
) s
WHERE rn = 1 AND timeofstay >= 48 * 3600;

-- Q1. 体重可用性（只有入科体重）
SELECT COUNT(*) AS n_cases_ge48h,
       COUNT(*) FILTER (WHERE adm_wt_kg BETWEEN 30 AND 250) AS n_valid_adm_wt,
       ROUND(100.0 * AVG((adm_wt_kg BETWEEN 30 AND 250)::int), 1) AS pct_valid_adm_wt,
       ROUND(100.0 * AVG((adm_wt_kg::numeric % 5 = 0)::int)
             FILTER (WHERE adm_wt_kg BETWEEN 30 AND 250), 1) AS pct_adm_wt_multiple_of_5kg  -- 估计值的提示
FROM f0s_cohort;

-- Q5. CRRT
SELECT COUNT(*) FILTER (WHERE hoursofcrrt > 0) AS n_crrt_by_cases_field,
       (SELECT COUNT(DISTINCT caseid) FROM sicdb.data_float_h_sub
         WHERE dataid IN (723, 730, 731, 732) AND caseid IN (SELECT caseid FROM f0s_cohort)) AS n_crrt_by_signal,
       (SELECT COUNT(DISTINCT caseid) FROM sicdb.data_float_h_sub
         WHERE dataid = 2022 AND caseid IN (SELECT caseid FROM f0s_cohort)) AS n_with_crrt_withdrawal
FROM f0s_cohort;

-- Q6a. medication 中按类别的入量记录（单位）
SELECT r.referencename, r.referenceunit,
       COUNT(*) AS n_rows, COUNT(DISTINCT m.caseid) AS n_cases,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY m.amount)::numeric, 1) AS median_amount
FROM sicdb.medication m
JOIN f0s_cohort c USING (caseid)
JOIN sicdb.d_references r ON r.referenceglobalid = m.drugid
GROUP BY 1, 2
ORDER BY n_rows DESC
LIMIT 30;

-- Q6a2. 最常见的 Fluid 条目
SELECT r.referenceglobalid, r.referencevalue, r.referenceunit,
       COUNT(DISTINCT m.caseid) AS n_cases,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY m.amount)::numeric, 1) AS median_amount
FROM sicdb.medication m
JOIN f0s_cohort c USING (caseid)
JOIN sicdb.d_references r ON r.referenceglobalid = m.drugid
WHERE r.referencename = 'Fluid'
GROUP BY 1, 2, 3
ORDER BY n_cases DESC
LIMIT 40;

-- Q6b. 每个 ICU 日是否有入量（Fluid，mL）/ 出量 / 尿量记录
WITH days AS (
  SELECT c.caseid, gs.d AS icu_day
  FROM f0s_cohort c
  CROSS JOIN LATERAL generate_series(0, FLOOR(c.los_h / 24)::int - 1) AS gs(d)
),
inp AS (
  SELECT DISTINCT m.caseid, FLOOR(m."offset" / 86400.0)::int AS icu_day
  FROM sicdb.medication m
  JOIN f0s_cohort c USING (caseid)
  JOIN sicdb.d_references r ON r.referenceglobalid = m.drugid
  WHERE r.referencename = 'Fluid' AND r.referenceunit = 'ml'
),
outp AS (
  SELECT f.caseid, FLOOR(f."offset" / 86400.0)::int AS icu_day,
         BOOL_OR(f.dataid = 725) AS has_uo
  FROM sicdb.data_float_h_sub f
  JOIN f0s_cohort c USING (caseid)
  WHERE f.dataid IN (725, 726, 2022) OR f.dataid BETWEEN 2309 AND 2321
  GROUP BY 1, 2
)
SELECT COUNT(*) AS n_patient_days,
       ROUND(100.0 * COUNT(inp.caseid)  / COUNT(*), 1)                 AS pct_days_with_fluid_input,
       ROUND(100.0 * COUNT(outp.caseid) / COUNT(*), 1)                 AS pct_days_with_output,
       ROUND(100.0 * COUNT(*) FILTER (WHERE outp.has_uo) / COUNT(*), 1) AS pct_days_with_urine
FROM days d
LEFT JOIN inp  USING (caseid, icu_day)
LEFT JOIN outp USING (caseid, icu_day);

-- Q6c. 尿量信号的数值性质（每小时累计量还是速率）
SELECT dataid, COUNT(*) AS n_rows,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY val)::numeric, 1) AS median_val,
       ROUND(percentile_cont(0.95) WITHIN GROUP (ORDER BY val)::numeric, 1) AS p95_val,
       ROUND(AVG(cnt)::numeric, 1) AS mean_cnt
FROM sicdb.data_float_h_sub
WHERE dataid IN (725, 726, 2022, 2200, 2201, 709)
GROUP BY dataid;
