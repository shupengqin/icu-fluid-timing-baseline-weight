-- =====================================================================
-- MIMIC-IV 第0步补充：区分"真实称重"与"重复录入"，并修正入量单位（mL）
-- 背景：224639 相邻记录间隔中位数 1.5h、69.9% 与前值相同 → 同一体重被反复录入
-- =====================================================================

DROP TABLE IF EXISTS f0_cohort;
CREATE TEMP TABLE f0_cohort AS
SELECT subject_id, hadm_id, stay_id, intime, outtime, first_careunit,
       EXTRACT(EPOCH FROM (outtime - intime)) / 3600.0 AS los_h
FROM (
  SELECT i.*, ROW_NUMBER() OVER (PARTITION BY subject_id ORDER BY intime) AS rn
  FROM mimiciv_icu.icustays i
) s
WHERE rn = 1 AND outtime - intime >= INTERVAL '48 hours';

DROP TABLE IF EXISTS f0_dw;
CREATE TEMP TABLE f0_dw AS
SELECT DISTINCT ON (c.stay_id, ce.charttime)
       c.stay_id, ce.charttime, ce.valuenum AS wt_kg,
       EXTRACT(EPOCH FROM (ce.charttime - c.intime)) / 3600.0 AS t_h,
       ce.storetime
FROM f0_cohort c
JOIN mimiciv_icu.chartevents ce ON ce.stay_id = c.stay_id
WHERE ce.itemid = 224639
  AND ce.valuenum BETWEEN 30 AND 250
  AND ce.charttime BETWEEN c.intime AND c.outtime
ORDER BY c.stay_id, ce.charttime;

-- F1. 每天录入几次 224639
SELECT n_per_day, COUNT(*) AS n_patient_days
FROM (SELECT stay_id, FLOOR(t_h / 24) AS d, LEAST(COUNT(*), 6) AS n_per_day FROM f0_dw GROUP BY 1, 2) x
GROUP BY 1 ORDER BY 1;   -- 6 = 6次及以上

-- F2. 同一天内的多条记录是否数值相同
SELECT COUNT(*) AS n_days_with_ge2,
       ROUND(100.0 * AVG((n_distinct = 1)::int), 1) AS pct_all_identical_within_day
FROM (SELECT stay_id, FLOOR(t_h / 24) AS d, COUNT(*) AS n, COUNT(DISTINCT wt_kg) AS n_distinct
      FROM f0_dw GROUP BY 1, 2 HAVING COUNT(*) >= 2) x;

-- F3. 两种"去重"序列
--   A: 每个 ICU 日取当天第一条；B: 只保留数值发生变化的记录（"新称重事件"）
DROP TABLE IF EXISTS f0_ev;
CREATE TEMP TABLE f0_ev AS
SELECT 'A_first_per_day'::text AS series, stay_id, charttime, wt_kg
FROM (SELECT DISTINCT ON (stay_id, FLOOR(t_h / 24)) stay_id, charttime, wt_kg
      FROM f0_dw ORDER BY stay_id, FLOOR(t_h / 24), charttime) a
UNION ALL
SELECT 'B_value_change', stay_id, charttime, wt_kg
FROM (SELECT stay_id, charttime, wt_kg,
             LAG(wt_kg) OVER (PARTITION BY stay_id ORDER BY charttime) AS prev
      FROM f0_dw) b
WHERE prev IS NULL OR wt_kg <> prev;

DROP TABLE IF EXISTS f0_ev_pairs;
CREATE TEMP TABLE f0_ev_pairs AS
SELECT x.*, EXTRACT(EPOCH FROM (t2 - t1)) / 3600.0 AS gap_h
FROM (
  SELECT series, stay_id,
         LAG(charttime) OVER (PARTITION BY series, stay_id ORDER BY charttime) AS t1, charttime AS t2,
         LAG(wt_kg)     OVER (PARTITION BY series, stay_id ORDER BY charttime) AS wt1, wt_kg AS wt2
  FROM f0_ev
) x
WHERE t1 IS NOT NULL;

-- F4. 去重后：≥2 次体重的患者数、间隔分布、相邻日相同比例
SELECT e.series,
       (SELECT COUNT(*) FROM (SELECT stay_id FROM f0_ev WHERE series = e.series
                              GROUP BY stay_id HAVING COUNT(*) >= 2) z)     AS n_stays_ge2,
       COUNT(*)                                                             AS n_pairs,
       ROUND(percentile_cont(0.25) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p25_h,
       ROUND(percentile_cont(0.50) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p50_h,
       ROUND(percentile_cont(0.75) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p75_h,
       ROUND(100.0 * AVG((gap_h <  12)::int), 1)                            AS pct_lt12,
       ROUND(100.0 * AVG((gap_h BETWEEN 12 AND 36)::int), 1)                AS pct_12_36,
       ROUND(100.0 * AVG((gap_h BETWEEN 18 AND 30)::int), 1)                AS pct_18_30,
       ROUND(100.0 * AVG((gap_h >  36)::int), 1)                            AS pct_gt36,
       COUNT(DISTINCT stay_id) FILTER (WHERE gap_h BETWEEN 12 AND 36)       AS n_stays_with_12_36_pair,
       ROUND(100.0 * AVG((wt1 = wt2)::int), 1)                              AS pct_identical_to_prev,
       ROUND(100.0 * AVG((ABS(wt2 - wt1) > 5 OR ABS(wt2 - wt1) > 0.10 * wt1)::int)
             FILTER (WHERE gap_h <= 36), 1)                                 AS pct_jump_le36h
FROM f0_ev_pairs e
GROUP BY e.series;

-- F5. 序列 A：连续 3 天体重完全相同（复制前值）的患者比例
WITH a AS (
  SELECT stay_id, wt_kg,
         LAG(wt_kg, 1) OVER (PARTITION BY stay_id ORDER BY charttime) AS l1,
         LAG(wt_kg, 2) OVER (PARTITION BY stay_id ORDER BY charttime) AS l2
  FROM f0_ev WHERE series = 'A_first_per_day'
)
SELECT COUNT(DISTINCT stay_id) FILTER (WHERE l2 IS NOT NULL)               AS n_stays_ge3_days,
       COUNT(DISTINCT stay_id) FILTER (WHERE wt_kg = l1 AND l1 = l2)        AS n_stays_3_identical_days
FROM a;

-- F6. 每个 ICU 日有"新称重事件"(序列B) 的比例，按 ICU 类型
WITH days AS (
  SELECT c.stay_id, c.first_careunit, gs.d AS icu_day
  FROM f0_cohort c
  CROSS JOIN LATERAL generate_series(0, FLOOR(c.los_h / 24)::int - 1) AS gs(d)
),
ev AS (
  SELECT DISTINCT e.stay_id, FLOOR(EXTRACT(EPOCH FROM (e.charttime - c.intime)) / 86400)::int AS icu_day
  FROM f0_ev e JOIN f0_cohort c USING (stay_id)
  WHERE e.series = 'B_value_change'
)
SELECT COALESCE(d.first_careunit, '== ALL ==') AS careunit,
       COUNT(*) AS n_patient_days,
       ROUND(100.0 * COUNT(ev.stay_id) / COUNT(*), 1) AS pct_days_with_new_weight
FROM days d LEFT JOIN ev USING (stay_id, icu_day)
GROUP BY ROLLUP (d.first_careunit)
HAVING COUNT(*) > 1000
ORDER BY n_patient_days DESC;

-- F7. 入量完整度（修正：amountuom 为 'mL'）
WITH days AS (
  SELECT c.stay_id, gs.d AS icu_day
  FROM f0_cohort c
  CROSS JOIN LATERAL generate_series(0, FLOOR(c.los_h / 24)::int - 1) AS gs(d)
),
inp AS (
  SELECT DISTINCT ie.stay_id, FLOOR(EXTRACT(EPOCH FROM (ie.starttime - c.intime)) / 86400)::int AS icu_day
  FROM mimiciv_icu.inputevents ie JOIN f0_cohort c USING (stay_id)
  WHERE LOWER(ie.amountuom) = 'ml'
)
SELECT COUNT(*) AS n_patient_days,
       ROUND(100.0 * COUNT(inp.stay_id) / COUNT(*), 1) AS pct_days_with_input_ml
FROM days d LEFT JOIN inp USING (stay_id, icu_day);

-- F8. 01-Drips 中 amountuom 非 mL 的泵注：能否从 ingredientevents 取到载液体积（Free Water）
SELECT di.label, COUNT(*) AS n_rows, COUNT(DISTINCT ig.stay_id) AS n_stays,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY ig.amount)::numeric, 1) AS median_amount, ig.amountuom
FROM mimiciv_icu.ingredientevents ig
JOIN f0_cohort c USING (stay_id)
JOIN mimiciv_icu.d_items di USING (itemid)
GROUP BY di.label, ig.amountuom
ORDER BY n_rows DESC
LIMIT 10;
