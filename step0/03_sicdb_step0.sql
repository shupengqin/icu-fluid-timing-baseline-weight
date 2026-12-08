-- =====================================================================
-- 方向F 第0步可行性检查 — SICdb (v1.0.x)，PostgreSQL
-- 假设：CSV 导入时列名已转为小写（若保留驼峰，需加双引号，如 "CaseID"）
-- 假设：offset / timeofstay 单位为秒（相对 ICU 入科）；S0 用分布核对
-- d_references 部分标签为德语，检索词同时包含德/英文
-- =====================================================================

-- ---------- S0. 单位核对 ----------
SELECT COUNT(*)                                                             AS n_cases,
       COUNT(DISTINCT patientid)                                            AS n_patients,
       percentile_cont(0.5) WITHIN GROUP (ORDER BY timeofstay)              AS median_timeofstay_raw,   -- 若 ~1e5 量级 → 秒
       percentile_cont(0.5) WITHIN GROUP (ORDER BY weightonadmission)       AS median_weight_raw,       -- 若 ~7e4 → 克；~75 → 千克
       COUNT(*) FILTER (WHERE weightonadmission IS NOT NULL)                AS n_with_adm_weight
FROM cases;

-- ---------- S1. 队列：每人首个病例，ICU LOS ≥ 48h ----------
DROP TABLE IF EXISTS f0s_cohort;
CREATE TEMP TABLE f0s_cohort AS
SELECT caseid, patientid, timeofstay / 3600.0 AS los_h,
       CASE WHEN weightonadmission > 1000 THEN weightonadmission / 1000.0
            ELSE weightonadmission END AS adm_wt_kg            -- 按 S0 结果确认
FROM (
  SELECT c.*, ROW_NUMBER() OVER (PARTITION BY patientid ORDER BY caseid) AS rn
  FROM cases c
) s
WHERE rn = 1
  AND timeofstay >= 48 * 3600;

-- ---------- S2. 体重条目发现 ----------
SELECT r.referenceglobalid, r.referencevalue, r.referenceunit,
       COUNT(*)                    AS n_rows,
       COUNT(DISTINCT f.caseid)    AS n_cases,
       percentile_cont(0.5) WITHIN GROUP (ORDER BY f.val) AS median_val
FROM d_references r
JOIN data_float_h f ON f.dataid = r.referenceglobalid
WHERE r.referencevalue ~* '(gewicht|weight|kg\M)'
GROUP BY 1, 2, 3
ORDER BY n_cases DESC;

-- S2b. 体重 ID 白名单：先自动生成，人工检查后删除不相关的行
DROP TABLE IF EXISTS f0s_wt_ids;
CREATE TEMP TABLE f0s_wt_ids AS
SELECT referenceglobalid AS dataid, referencevalue
FROM d_references
WHERE referencevalue ~* '(gewicht|weight)';
SELECT * FROM f0s_wt_ids;
-- DELETE FROM f0s_wt_ids WHERE dataid IN (...);   -- ← 剔除"理想体重""出生体重"等

-- ---------- S3. 体重记录（kg、30–250、同一小时去重） ----------
-- data_float_h 为小时聚合，时间分辨率 1h
DROP TABLE IF EXISTS f0s_wt;
CREATE TEMP TABLE f0s_wt AS
SELECT DISTINCT ON (caseid, t_h) *
FROM (
  SELECT f.caseid, f.dataid, f."offset" / 3600.0 AS t_h,
         CASE WHEN f.val > 1000 THEN f.val / 1000.0 ELSE f.val END AS wt_kg
  FROM f0s_cohort c
  JOIN data_float_h f ON f.caseid = c.caseid
  WHERE f.dataid IN (SELECT dataid FROM f0s_wt_ids)
    AND f."offset" BETWEEN -12 * 3600 AND c.los_h * 3600
) x
WHERE wt_kg BETWEEN 30 AND 250
ORDER BY caseid, t_h;

-- ---------- Q1. 关键数 #1 ----------
WITH w AS (SELECT caseid, COUNT(*) AS n_wt FROM f0s_wt GROUP BY 1)
SELECT COUNT(*)                                                         AS n_cases_ge48h,
       COUNT(*) FILTER (WHERE c.adm_wt_kg BETWEEN 30 AND 250)           AS n_valid_adm_wt,
       COUNT(*) FILTER (WHERE w.n_wt >= 1)                               AS n_ge1_charted_wt,
       COUNT(*) FILTER (WHERE w.n_wt >= 2)                               AS n_ge2_charted_wt,
       ROUND(100.0 * COUNT(*) FILTER (WHERE w.n_wt >= 2) / COUNT(*), 1)  AS pct_ge2
FROM f0s_cohort c
LEFT JOIN w USING (caseid);

-- ---------- Q2. 关键数 #2：每个 ICU 日有体重的比例 ----------
WITH days AS (
  SELECT c.caseid, gs.d AS icu_day
  FROM f0s_cohort c
  CROSS JOIN LATERAL generate_series(0, FLOOR(c.los_h / 24)::int - 1) AS gs(d)
),
wd AS (SELECT DISTINCT caseid, FLOOR(t_h / 24)::int AS icu_day FROM f0s_wt WHERE t_h >= 0)
SELECT LEAST(d.icu_day, 14)                                 AS icu_day_14plus,
       COUNT(*)                                             AS n_patient_days,
       ROUND(100.0 * COUNT(wd.caseid) / COUNT(*), 1)        AS pct_days_with_weight
FROM days d
LEFT JOIN wd USING (caseid, icu_day)
GROUP BY ROLLUP (LEAST(d.icu_day, 14))
ORDER BY 1 NULLS LAST;

-- ---------- S4 / Q3 / Q4. 配对、间隔分布、复制前值 ----------
DROP TABLE IF EXISTS f0s_pairs;
CREATE TEMP TABLE f0s_pairs AS
SELECT x.*, t2 - t1 AS gap_h
FROM (
  SELECT caseid,
         LAG(t_h)   OVER (PARTITION BY caseid ORDER BY t_h) AS t1, t_h   AS t2,
         LAG(wt_kg) OVER (PARTITION BY caseid ORDER BY t_h) AS wt1, wt_kg AS wt2
  FROM f0s_wt
) x
WHERE t1 IS NOT NULL;

SELECT COUNT(*)                                                         AS n_pairs,
       COUNT(DISTINCT caseid)                                           AS n_cases,
       ROUND(percentile_cont(0.10) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p10_h,
       ROUND(percentile_cont(0.25) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p25_h,
       ROUND(percentile_cont(0.50) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p50_h,
       ROUND(percentile_cont(0.75) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p75_h,
       ROUND(percentile_cont(0.90) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p90_h,
       ROUND(100.0 * AVG((gap_h <  12)::int), 1)                        AS pct_lt12,
       ROUND(100.0 * AVG((gap_h BETWEEN 12 AND 36)::int), 1)            AS pct_12_36,
       ROUND(100.0 * AVG((gap_h BETWEEN 18 AND 30)::int), 1)            AS pct_18_30,
       ROUND(100.0 * AVG((gap_h >  36)::int), 1)                        AS pct_gt36,
       COUNT(DISTINCT caseid) FILTER (WHERE gap_h BETWEEN 12 AND 36)    AS n_cases_with_12_36_pair
FROM f0s_pairs;

SELECT COUNT(*)                                                         AS n_pairs_le36h,
       ROUND(100.0 * AVG((wt2 = wt1)::int), 1)                          AS pct_identical_to_prev,
       ROUND(100.0 * AVG((ABS(wt2 - wt1) > 5 OR ABS(wt2 - wt1) > 0.10 * wt1)::int), 1) AS pct_jump_gt5kg_or_10pct
FROM f0s_pairs
WHERE gap_h <= 36;

-- ---------- Q5 / Q6. 出入量与 CRRT 条目发现：看每个候选条目在哪张表 ----------
WITH cand AS (
  SELECT referenceglobalid AS id, referencevalue, referenceunit
  FROM d_references
  WHERE referencevalue ~* '(urin|harn|diures|drain|magen|sonde|stuhl|bilanz|einfuhr|ausfuhr|output|intake|balance|verlust|blut|ultrafilt|filtrat|entzug|dialys|cvvh|crrt|citrat|hämofilt|haemofilt|prisma)'
)
SELECT 'data_float_h' AS tbl, cand.id, cand.referencevalue, cand.referenceunit,
       COUNT(DISTINCT f.caseid) AS n_cases, COUNT(*) AS n_rows
FROM cand JOIN data_float_h f ON f.dataid = cand.id
GROUP BY 2, 3, 4
UNION ALL
SELECT 'data_range', cand.id, cand.referencevalue, cand.referenceunit,
       COUNT(DISTINCT r.caseid), COUNT(*)
FROM cand JOIN data_range r ON r.dataid = cand.id
GROUP BY 2, 3, 4
UNION ALL
SELECT 'medication', cand.id, cand.referencevalue, cand.referenceunit,
       COUNT(DISTINCT m.caseid), COUNT(*)
FROM cand JOIN medication m ON m.drugid = cand.id
GROUP BY 2, 3, 4
ORDER BY n_cases DESC;

-- Q6b. medication 中最常见的条目及单位：确认晶体/胶体/血制品/营养是否以 mL 记录、载液是否单独记录
SELECT r.referenceglobalid, r.referencevalue, r.referenceunit,
       COUNT(DISTINCT m.caseid) AS n_cases, COUNT(*) AS n_rows,
       percentile_cont(0.5) WITHIN GROUP (ORDER BY m.amount) AS median_amount
FROM medication m
JOIN f0s_cohort c ON c.caseid = m.caseid
JOIN d_references r ON r.referenceglobalid = m.drugid
GROUP BY 1, 2, 3
ORDER BY n_cases DESC
LIMIT 150;
