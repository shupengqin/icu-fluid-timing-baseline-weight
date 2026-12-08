-- =====================================================================
-- 方向F 第0步可行性检查 — MIMIC-IV (v2.x/v3.x)，PostgreSQL
-- 模式名按 mimic-code 默认：mimiciv_icu
-- 用法：按顺序执行；M1/M2/M5 建临时表，后续查询依赖它们（同一会话内）
-- 体重有效范围 30–250 kg；磅→千克 ×0.453592
-- =====================================================================

-- ---------- M0. 核对体重相关 itemid ----------
SELECT itemid, label, abbreviation, linksto, unitname, category
FROM mimiciv_icu.d_items
WHERE label ILIKE '%weight%'
ORDER BY itemid;
-- 预期：224639 Daily Weight (kg)；226512 Admission Weight (Kg)；226531 Admission Weight (lbs.)

-- ---------- M1. 队列：每人首次 ICU，ICU LOS ≥ 48h ----------
DROP TABLE IF EXISTS f0_cohort;
CREATE TEMP TABLE f0_cohort AS
SELECT subject_id, hadm_id, stay_id, intime, outtime, first_careunit,
       EXTRACT(EPOCH FROM (outtime - intime)) / 3600.0 AS los_h
FROM (
  SELECT i.*, ROW_NUMBER() OVER (PARTITION BY subject_id ORDER BY intime) AS rn
  FROM mimiciv_icu.icustays i
) s
WHERE rn = 1
  AND outtime - intime >= INTERVAL '48 hours';

-- ---------- M2. 体重记录（kg、30–250、同一时刻去重，优先保留每日体重） ----------
DROP TABLE IF EXISTS f0_wt;
CREATE TEMP TABLE f0_wt AS
SELECT DISTINCT ON (c.stay_id, ce.charttime)
       c.stay_id, ce.charttime, ce.itemid,
       CASE WHEN ce.itemid = 226531 THEN ce.valuenum * 0.453592 ELSE ce.valuenum END AS wt_kg,
       EXTRACT(EPOCH FROM (ce.charttime - c.intime)) / 3600.0 AS t_h
FROM f0_cohort c
JOIN mimiciv_icu.chartevents ce ON ce.stay_id = c.stay_id
WHERE ce.itemid IN (224639, 226512, 226531)
  AND ce.valuenum IS NOT NULL
  AND ce.charttime BETWEEN c.intime - INTERVAL '12 hours' AND c.outtime
  AND (CASE WHEN ce.itemid = 226531 THEN ce.valuenum * 0.453592 ELSE ce.valuenum END) BETWEEN 30 AND 250
ORDER BY c.stay_id, ce.charttime, (ce.itemid = 224639) DESC;

-- M2b. 被范围过滤掉的比例（清洗报告用）
SELECT ce.itemid,
       COUNT(*) AS n_raw,
       COUNT(*) FILTER (WHERE (CASE WHEN ce.itemid = 226531 THEN ce.valuenum * 0.453592 ELSE ce.valuenum END)
                              NOT BETWEEN 30 AND 250) AS n_out_of_range
FROM f0_cohort c
JOIN mimiciv_icu.chartevents ce ON ce.stay_id = c.stay_id
WHERE ce.itemid IN (224639, 226512, 226531) AND ce.valuenum IS NOT NULL
GROUP BY ce.itemid;

-- ---------- Q1. 关键数 #1：≥2 次体重的患者数（总体 + 按 ICU 类型） ----------
WITH w AS (
  SELECT stay_id,
         COUNT(*)                                   AS n_any,
         COUNT(*) FILTER (WHERE itemid = 224639)    AS n_daily
  FROM f0_wt
  GROUP BY stay_id
)
SELECT COALESCE(c.first_careunit, '== ALL ==')                 AS careunit,
       COUNT(*)                                                AS n_stays_ge48h,
       COUNT(*) FILTER (WHERE w.n_any   >= 2)                  AS n_ge2_any_weight,
       COUNT(*) FILTER (WHERE w.n_daily >= 2)                  AS n_ge2_daily_weight,
       ROUND(100.0 * COUNT(*) FILTER (WHERE w.n_daily >= 2) / COUNT(*), 1) AS pct_ge2_daily
FROM f0_cohort c
LEFT JOIN w USING (stay_id)
GROUP BY ROLLUP (c.first_careunit)
ORDER BY n_stays_ge48h DESC;

-- ---------- Q2. 关键数 #2：每个 ICU 日有体重记录的比例 ----------
-- ICU 日 = 从 intime 起每 24h；只计完整的 24h 日
WITH days AS (
  SELECT c.stay_id, gs.d AS icu_day
  FROM f0_cohort c
  CROSS JOIN LATERAL generate_series(0, FLOOR(c.los_h / 24)::int - 1) AS gs(d)
),
wd AS (
  SELECT stay_id, FLOOR(t_h / 24)::int AS icu_day,
         BOOL_OR(itemid = 224639) AS has_daily
  FROM f0_wt
  WHERE t_h >= 0
  GROUP BY 1, 2
)
SELECT LEAST(d.icu_day, 14)                                         AS icu_day_14plus,
       COUNT(*)                                                     AS n_patient_days,
       ROUND(100.0 * COUNT(wd.stay_id) / COUNT(*), 1)               AS pct_any_weight,
       ROUND(100.0 * COUNT(*) FILTER (WHERE wd.has_daily) / COUNT(*), 1) AS pct_daily_weight
FROM days d
LEFT JOIN wd USING (stay_id, icu_day)
GROUP BY ROLLUP (LEAST(d.icu_day, 14))
ORDER BY 1 NULLS LAST;   -- NULL 行 = 全部 ICU 日合计

-- ---------- M3. 相邻两次称重配对 ----------
DROP TABLE IF EXISTS f0_pairs;
CREATE TEMP TABLE f0_pairs AS
SELECT x.*, EXTRACT(EPOCH FROM (t2 - t1)) / 3600.0 AS gap_h
FROM (
  SELECT 'any_weight'::text AS series, stay_id,
         LAG(charttime) OVER (PARTITION BY stay_id ORDER BY charttime) AS t1, charttime AS t2,
         LAG(wt_kg)     OVER (PARTITION BY stay_id ORDER BY charttime) AS wt1, wt_kg     AS wt2
  FROM f0_wt
  UNION ALL
  SELECT 'daily_224639', stay_id,
         LAG(charttime) OVER (PARTITION BY stay_id ORDER BY charttime), charttime,
         LAG(wt_kg)     OVER (PARTITION BY stay_id ORDER BY charttime), wt_kg
  FROM f0_wt
  WHERE itemid = 224639
) x
WHERE t1 IS NOT NULL;

-- ---------- Q3. 两次体重的间隔分布 ----------
SELECT series,
       COUNT(*)                                                         AS n_pairs,
       COUNT(DISTINCT stay_id)                                          AS n_stays,
       ROUND(percentile_cont(0.10) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p10_h,
       ROUND(percentile_cont(0.25) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p25_h,
       ROUND(percentile_cont(0.50) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p50_h,
       ROUND(percentile_cont(0.75) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p75_h,
       ROUND(percentile_cont(0.90) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p90_h,
       ROUND(100.0 * AVG((gap_h <  12)::int), 1)                        AS pct_lt12,
       ROUND(100.0 * AVG((gap_h BETWEEN 12 AND 36)::int), 1)            AS pct_12_36,
       ROUND(100.0 * AVG((gap_h BETWEEN 18 AND 30)::int), 1)            AS pct_18_30,
       ROUND(100.0 * AVG((gap_h >  36)::int), 1)                        AS pct_gt36,
       COUNT(DISTINCT stay_id) FILTER (WHERE gap_h BETWEEN 12 AND 36)   AS n_stays_with_12_36_pair
FROM f0_pairs
GROUP BY series;

-- ---------- Q4. "复制前值"与可疑跳变（清洗预览） ----------
SELECT series,
       COUNT(*)                                                         AS n_pairs_le36h,
       ROUND(100.0 * AVG((wt2 = wt1)::int), 1)                          AS pct_identical_to_prev,
       ROUND(100.0 * AVG((ABS(wt2 - wt1) > 5 OR ABS(wt2 - wt1) > 0.10 * wt1)::int), 1) AS pct_jump_gt5kg_or_10pct
FROM f0_pairs
WHERE gap_h <= 36
GROUP BY series;

-- 连续 ≥3 次完全相同的每日体重；以及每日体重 = 入科体重的比例
WITH d AS (
  SELECT stay_id, wt_kg,
         LAG(wt_kg, 1) OVER (PARTITION BY stay_id ORDER BY charttime) AS l1,
         LAG(wt_kg, 2) OVER (PARTITION BY stay_id ORDER BY charttime) AS l2
  FROM f0_wt WHERE itemid = 224639
),
adm AS (
  SELECT DISTINCT ON (stay_id) stay_id, wt_kg AS adm_wt
  FROM f0_wt WHERE itemid IN (226512, 226531)
  ORDER BY stay_id, charttime
)
SELECT COUNT(DISTINCT d.stay_id)                                        AS n_stays_with_daily,
       COUNT(DISTINCT d.stay_id) FILTER (WHERE d.wt_kg = d.l1 AND d.l1 = d.l2) AS n_stays_3_identical_in_row,
       ROUND(100.0 * AVG((ABS(d.wt_kg - a.adm_wt) < 0.05)::int), 1)     AS pct_daily_equal_admission_wt
FROM d
LEFT JOIN adm a USING (stay_id);

-- ---------- M4. CRRT：发现相关 itemid ----------
SELECT itemid, label, linksto, unitname, category
FROM mimiciv_icu.d_items
WHERE label ~* '(crrt|cvvh|dialys|ultrafilt|fluid removal|effluent|scuf|replacement|prismaflex|citrate)'
ORDER BY linksto, itemid;

-- ---------- M5. CRRT 患者（itemid 请用 M4 结果核对） ----------
DROP TABLE IF EXISTS f0_crrt;
CREATE TEMP TABLE f0_crrt AS
SELECT DISTINCT p.stay_id
FROM mimiciv_icu.procedureevents p
JOIN f0_cohort c USING (stay_id)
WHERE p.itemid IN (225802, 225803, 225809, 225955)   -- Dialysis-CRRT / CVVHD / CVVHDF / SCUF（核对）
UNION
SELECT DISTINCT ce.stay_id
FROM mimiciv_icu.chartevents ce
JOIN f0_cohort c USING (stay_id)
WHERE ce.itemid = 227290;                            -- CRRT mode（核对）

SELECT COUNT(*) AS n_crrt_stays FROM f0_crrt;

-- ---------- Q5. 关键数 #3：CRRT 净超滤记在哪里 ----------
-- 在 CRRT 患者中，各候选 itemid 出现在哪张表、覆盖多少患者
WITH cand AS (
  SELECT itemid, label, linksto, unitname
  FROM mimiciv_icu.d_items
  WHERE label ~* '(crrt|cvvh|dialys|ultrafilt|fluid removal|effluent|scuf|replacement|prismaflex|citrate)'
),
x AS (
  SELECT stay_id, itemid FROM mimiciv_icu.chartevents      WHERE stay_id IN (SELECT stay_id FROM f0_crrt)
  UNION ALL
  SELECT stay_id, itemid FROM mimiciv_icu.outputevents     WHERE stay_id IN (SELECT stay_id FROM f0_crrt)
  UNION ALL
  SELECT stay_id, itemid FROM mimiciv_icu.inputevents      WHERE stay_id IN (SELECT stay_id FROM f0_crrt)
  UNION ALL
  SELECT stay_id, itemid FROM mimiciv_icu.procedureevents  WHERE stay_id IN (SELECT stay_id FROM f0_crrt)
)
SELECT cand.linksto, cand.itemid, cand.label, cand.unitname,
       COUNT(DISTINCT x.stay_id)                                          AS n_crrt_stays,
       ROUND(100.0 * COUNT(DISTINCT x.stay_id) / (SELECT COUNT(*) FROM f0_crrt), 1) AS pct_of_crrt,
       COUNT(*)                                                           AS n_rows
FROM x
JOIN cand USING (itemid)
GROUP BY 1, 2, 3, 4
ORDER BY n_crrt_stays DESC;
-- 重点看：224191 Hourly Patient Fluid Removal（chartevents）与 outputevents 中的 Ultrafiltrate 类条目
-- 是否两处都有 → 决定净超滤取哪一处，避免重复计数

-- ---------- Q6. 出入量完整度 ----------
-- Q6a. inputevents 的单位分布（药物载液是否以 mL 记录）
SELECT ie.ordercategoryname, ie.amountuom,
       COUNT(*) AS n_rows, COUNT(DISTINCT ie.stay_id) AS n_stays
FROM mimiciv_icu.inputevents ie
JOIN f0_cohort c USING (stay_id)
GROUP BY 1, 2
ORDER BY 1, 3 DESC;

-- Q6b. 每个 ICU 日是否有入量 / 出量 / 尿量记录
WITH days AS (
  SELECT c.stay_id, c.intime, gs.d AS icu_day
  FROM f0_cohort c
  CROSS JOIN LATERAL generate_series(0, FLOOR(c.los_h / 24)::int - 1) AS gs(d)
),
inp AS (
  SELECT DISTINCT ie.stay_id, FLOOR(EXTRACT(EPOCH FROM (ie.starttime - c.intime)) / 86400)::int AS icu_day
  FROM mimiciv_icu.inputevents ie JOIN f0_cohort c USING (stay_id)
  WHERE ie.amountuom = 'ml'
),
outp AS (
  SELECT oe.stay_id, FLOOR(EXTRACT(EPOCH FROM (oe.charttime - c.intime)) / 86400)::int AS icu_day,
         BOOL_OR(di.label ~* '(foley|void|urine|condom|nephrostomy|straight cath|ureteral)') AS has_uo
  FROM mimiciv_icu.outputevents oe
  JOIN f0_cohort c USING (stay_id)
  JOIN mimiciv_icu.d_items di USING (itemid)
  GROUP BY 1, 2
)
SELECT COUNT(*)                                                              AS n_patient_days,
       ROUND(100.0 * COUNT(inp.stay_id)  / COUNT(*), 1)                      AS pct_days_with_input_ml,
       ROUND(100.0 * COUNT(outp.stay_id) / COUNT(*), 1)                      AS pct_days_with_output,
       ROUND(100.0 * COUNT(*) FILTER (WHERE outp.has_uo) / COUNT(*), 1)      AS pct_days_with_urine
FROM days d
LEFT JOIN inp  USING (stay_id, icu_day)
LEFT JOIN outp USING (stay_id, icu_day);
