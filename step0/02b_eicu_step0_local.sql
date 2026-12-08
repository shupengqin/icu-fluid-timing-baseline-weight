-- =====================================================================
-- 方向F 第0步可行性检查 — eICU-CRD v2.0，PostgreSQL
-- 本地库模式名：public
-- 所有 offset 单位为分钟（相对 ICU 入科）
-- 用法：先跑 E1 发现查询，看清体重 cellpath，再按需改 E2 的筛选条件
-- =====================================================================

-- ---------- E0. 队列：每人首个住院的首个 ICU 单元，ICU LOS ≥ 48h ----------
-- 注：eICU 跨住院排序信息有限，这里按 hospitaldischargeyear、patienthealthsystemstayid 近似取首次
DROP TABLE IF EXISTS f0e_cohort;
CREATE TEMP TABLE f0e_cohort AS
SELECT patientunitstayid, uniquepid, hospitalid, unittype, unitdischargeoffset,
       unitdischargeoffset / 60.0 AS los_h,
       admissionweight, dischargeweight
FROM (
  SELECT p.*,
         ROW_NUMBER() OVER (PARTITION BY uniquepid
                            ORDER BY hospitaldischargeyear, patienthealthsystemstayid, unitvisitnumber) AS rn
  FROM public.patient p
) s
WHERE rn = 1
  AND unitdischargeoffset >= 2880;

-- ---------- E1. 体重来源发现 ----------
-- E1a. intakeoutput 中的体重条目（护理记录体重，主要来源）
SELECT io.cellpath, io.celllabel,
       COUNT(*)                                  AS n_rows,
       COUNT(DISTINCT io.patientunitstayid)      AS n_stays,
       percentile_cont(0.5) WITHIN GROUP (ORDER BY io.cellvaluenumeric) AS median_value
FROM public.intakeoutput io
WHERE io.cellpath ILIKE '%weight%' OR io.celllabel ILIKE '%weight%'
GROUP BY 1, 2
ORDER BY n_stays DESC;

-- E1b. physicalexam 中的体重（Progress note 里的 Admission/Current/Delta）
SELECT physicalexampath,
       COUNT(*) AS n_rows, COUNT(DISTINCT patientunitstayid) AS n_stays
FROM public.physicalexam
WHERE physicalexampath ILIKE '%weight%'
GROUP BY 1
ORDER BY n_stays DESC
LIMIT 50;

-- E1c.（可选，nursecharting 很大，较慢）
-- SELECT nursingchartcelltypecat, nursingchartcelltypevallabel, nursingchartcelltypevalname,
--        COUNT(*), COUNT(DISTINCT patientunitstayid)
-- FROM public.nursecharting
-- WHERE nursingchartcelltypevallabel ILIKE '%weight%' OR nursingchartcelltypevalname ILIKE '%weight%'
-- GROUP BY 1, 2, 3 ORDER BY 5 DESC;

-- ---------- E1d. patient 表入科/出科体重 ----------
SELECT COUNT(*)                                                               AS n_stays_ge48h,
       COUNT(*) FILTER (WHERE admissionweight BETWEEN 30 AND 250)             AS n_valid_adm_wt,
       COUNT(*) FILTER (WHERE admissionweight BETWEEN 30 AND 250
                          AND dischargeweight BETWEEN 30 AND 250)             AS n_valid_adm_and_dis_wt,
       ROUND(100.0 * AVG((admissionweight = dischargeweight)::int)
             FILTER (WHERE admissionweight BETWEEN 30 AND 250
                       AND dischargeweight BETWEEN 30 AND 250), 1)            AS pct_dis_equal_adm  -- 复制前值指标
FROM f0e_cohort;

-- ---------- E2. 护理记录体重（kg、30–250、同一 offset 去重） ----------
-- ← 筛选条件按 E1a 结果调整；默认用 "Bodyweight (kg)/(lb)"
DROP TABLE IF EXISTS f0e_wt;
CREATE TEMP TABLE f0e_wt AS
SELECT DISTINCT ON (patientunitstayid, offset_min) *
FROM (
  SELECT c.patientunitstayid, c.hospitalid,
         io.intakeoutputoffset AS offset_min,
         CASE WHEN io.cellpath ILIKE '%(lb)%' OR io.celllabel ILIKE '%(lb)%'
              THEN io.cellvaluenumeric * 0.453592
              ELSE io.cellvaluenumeric END AS wt_kg
  FROM f0e_cohort c
  JOIN public.intakeoutput io USING (patientunitstayid)
  WHERE io.cellpath ILIKE '%Bodyweight%'
    AND io.cellvaluenumeric IS NOT NULL
    AND io.intakeoutputoffset BETWEEN -720 AND c.unitdischargeoffset
) x
WHERE wt_kg BETWEEN 30 AND 250
ORDER BY patientunitstayid, offset_min, wt_kg;  -- kg/lb 两行并存时结果可复现

-- ---------- Q1. 关键数 #1：≥2 次护理记录体重的患者数 ----------
WITH w AS (SELECT patientunitstayid, COUNT(*) AS n_wt FROM f0e_wt GROUP BY 1)
SELECT COALESCE(c.unittype, '== ALL ==')                                 AS unittype,
       COUNT(*)                                                         AS n_stays_ge48h,
       COUNT(*) FILTER (WHERE w.n_wt >= 1)                               AS n_ge1_nurse_wt,
       COUNT(*) FILTER (WHERE w.n_wt >= 2)                               AS n_ge2_nurse_wt,
       ROUND(100.0 * COUNT(*) FILTER (WHERE w.n_wt >= 2) / COUNT(*), 1)  AS pct_ge2,
       COUNT(DISTINCT c.hospitalid) FILTER (WHERE w.n_wt >= 2)           AS n_hosp_contributing
FROM f0e_cohort c
LEFT JOIN w USING (patientunitstayid)
GROUP BY ROLLUP (c.unittype)
ORDER BY n_stays_ge48h DESC;

-- ---------- Q2. 关键数 #2：每个 ICU 日有体重的比例 ----------
WITH days AS (
  SELECT c.patientunitstayid, gs.d AS icu_day
  FROM f0e_cohort c
  CROSS JOIN LATERAL generate_series(0, FLOOR(c.los_h / 24)::int - 1) AS gs(d)
),
wd AS (
  SELECT DISTINCT patientunitstayid, FLOOR(offset_min / 1440.0)::int AS icu_day
  FROM f0e_wt WHERE offset_min >= 0
)
SELECT LEAST(d.icu_day, 14)                                         AS icu_day_14plus,
       COUNT(*)                                                     AS n_patient_days,
       ROUND(100.0 * COUNT(wd.patientunitstayid) / COUNT(*), 1)     AS pct_days_with_weight
FROM days d
LEFT JOIN wd USING (patientunitstayid, icu_day)
GROUP BY ROLLUP (LEAST(d.icu_day, 14))
ORDER BY 1 NULLS LAST;

-- ---------- E3. 相邻称重配对 ----------
DROP TABLE IF EXISTS f0e_pairs;
CREATE TEMP TABLE f0e_pairs AS
SELECT x.*, (t2 - t1) / 60.0 AS gap_h
FROM (
  SELECT patientunitstayid, hospitalid,
         LAG(offset_min) OVER (PARTITION BY patientunitstayid ORDER BY offset_min) AS t1, offset_min AS t2,
         LAG(wt_kg)      OVER (PARTITION BY patientunitstayid ORDER BY offset_min) AS wt1, wt_kg     AS wt2
  FROM f0e_wt
) x
WHERE t1 IS NOT NULL;

-- ---------- Q3. 间隔分布 ----------
SELECT COUNT(*)                                                         AS n_pairs,
       COUNT(DISTINCT patientunitstayid)                                AS n_stays,
       ROUND(percentile_cont(0.10) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p10_h,
       ROUND(percentile_cont(0.25) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p25_h,
       ROUND(percentile_cont(0.50) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p50_h,
       ROUND(percentile_cont(0.75) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p75_h,
       ROUND(percentile_cont(0.90) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p90_h,
       ROUND(100.0 * AVG((gap_h <  12)::int), 1)                        AS pct_lt12,
       ROUND(100.0 * AVG((gap_h BETWEEN 12 AND 36)::int), 1)            AS pct_12_36,
       ROUND(100.0 * AVG((gap_h BETWEEN 18 AND 30)::int), 1)            AS pct_18_30,
       ROUND(100.0 * AVG((gap_h >  36)::int), 1)                        AS pct_gt36,
       COUNT(DISTINCT patientunitstayid) FILTER (WHERE gap_h BETWEEN 12 AND 36) AS n_stays_with_12_36_pair
FROM f0e_pairs;

-- ---------- Q4. 复制前值与可疑跳变 ----------
SELECT COUNT(*)                                                         AS n_pairs_le36h,
       ROUND(100.0 * AVG((wt2 = wt1)::int), 1)                          AS pct_identical_to_prev,
       ROUND(100.0 * AVG((ABS(wt2 - wt1) > 5 OR ABS(wt2 - wt1) > 0.10 * wt1)::int), 1) AS pct_jump_gt5kg_or_10pct
FROM f0e_pairs
WHERE gap_h <= 36;

-- ---------- Q5. 关键数 #3：CRRT / 透析与净超滤记录位置 ----------
-- Q5a. treatment 表中的透析/CRRT
SELECT treatmentstring, COUNT(DISTINCT patientunitstayid) AS n_stays
FROM public.treatment
WHERE treatmentstring ~* '(dialysis|c v v h|cvvh|crrt|ultrafiltration|scuf)'
GROUP BY 1
ORDER BY 2 DESC;

-- Q5b. intakeoutput 中与透析相关的 cellpath（净超滤/置换液可能在这里）
SELECT io.cellpath, io.celllabel,
       COUNT(*) AS n_rows, COUNT(DISTINCT io.patientunitstayid) AS n_stays,
       percentile_cont(0.5) WITHIN GROUP (ORDER BY io.cellvaluenumeric) AS median_value
FROM public.intakeoutput io
WHERE (io.cellpath || ' ' || io.celllabel) ~* '(dialys|crrt|cvvh|ultrafilt|fluid removal|effluent|scuf|\muf\M|replacement)'
GROUP BY 1, 2
ORDER BY n_stays DESC
LIMIT 100;

-- Q5c. CRRT 患者中，dialysistotal 字段 / 透析 cellpath 的覆盖率与符号
DROP TABLE IF EXISTS f0e_crrt;
CREATE TEMP TABLE f0e_crrt AS
SELECT DISTINCT t.patientunitstayid
FROM public.treatment t
JOIN f0e_cohort c USING (patientunitstayid)
WHERE t.treatmentstring ~* '(c v v h|cvvh|crrt|scuf|ultrafiltration)';   -- 按 Q5a 结果核对

SELECT (SELECT COUNT(*) FROM f0e_crrt)                                                       AS n_crrt_stays,
       COUNT(DISTINCT io.patientunitstayid) FILTER (WHERE io.dialysistotal <> 0)              AS n_with_dialysistotal,
       COUNT(DISTINCT io.patientunitstayid) FILTER (WHERE (io.cellpath || ' ' || io.celllabel)
                                                          ~* '(dialys|crrt|cvvh|ultrafilt|fluid removal|effluent)') AS n_with_dialysis_cell,
       COUNT(*) FILTER (WHERE io.dialysistotal < 0)                                          AS n_rows_dialysistotal_neg,
       COUNT(*) FILTER (WHERE io.dialysistotal > 0)                                          AS n_rows_dialysistotal_pos
FROM public.intakeoutput io
WHERE io.patientunitstayid IN (SELECT patientunitstayid FROM f0e_crrt);

-- ---------- E4. 按医院的出入量完整度（用于筛选记录完整的医院） ----------
DROP TABLE IF EXISTS f0e_hosp;
CREATE TEMP TABLE f0e_hosp AS
WITH days AS (
  SELECT c.patientunitstayid, c.hospitalid, gs.d AS icu_day
  FROM f0e_cohort c
  CROSS JOIN LATERAL generate_series(0, FLOOR(c.los_h / 24)::int - 1) AS gs(d)
),
io AS (
  SELECT io.patientunitstayid, FLOOR(io.intakeoutputoffset / 1440.0)::int AS icu_day,
         BOOL_OR(io.cellpath ILIKE '%|Intake (ml)|%')                                AS has_in,
         BOOL_OR(io.cellpath ILIKE '%|Output (ml)|%')                                AS has_out,
         BOOL_OR(io.cellpath ILIKE '%|Output (ml)|%'
                 AND (io.cellpath || ' ' || io.celllabel) ~* '(urin|foley|void)')     AS has_uo
  FROM public.intakeoutput io
  JOIN f0e_cohort c USING (patientunitstayid)
  WHERE io.intakeoutputoffset >= 0
  GROUP BY 1, 2
),
wt AS (SELECT patientunitstayid, COUNT(*) AS n_wt FROM f0e_wt GROUP BY 1),
h_io AS (
  SELECT d.hospitalid,
         COUNT(DISTINCT d.patientunitstayid)                   AS n_stays,
         COUNT(*)                                              AS n_days,
         AVG(COALESCE(io.has_in,  false)::int)                 AS frac_days_in,
         AVG(COALESCE(io.has_out, false)::int)                 AS frac_days_out,
         AVG(COALESCE(io.has_uo,  false)::int)                 AS frac_days_uo
  FROM days d
  LEFT JOIN io USING (patientunitstayid, icu_day)
  GROUP BY d.hospitalid
),
h_wt AS (
  SELECT c.hospitalid, AVG((COALESCE(wt.n_wt, 0) >= 2)::int) AS frac_stays_ge2_wt
  FROM f0e_cohort c LEFT JOIN wt USING (patientunitstayid)
  GROUP BY c.hospitalid
)
SELECT * FROM h_io JOIN h_wt USING (hospitalid);

-- E4a. 医院明细
SELECT hospitalid, n_stays, n_days,
       ROUND(100 * frac_days_in, 1)      AS pct_days_in,
       ROUND(100 * frac_days_out, 1)     AS pct_days_out,
       ROUND(100 * frac_days_uo, 1)      AS pct_days_uo,
       ROUND(100 * frac_stays_ge2_wt, 1) AS pct_stays_ge2_wt
FROM f0e_hosp
ORDER BY n_stays DESC;

-- E4b. 不同完整度阈值下保留的医院数与患者数（阈值可调）
SELECT thr,
       COUNT(*)                              AS n_hosp_kept,
       SUM(n_stays)                          AS n_stays_kept,
       SUM(ROUND(n_stays * frac_stays_ge2_wt)) AS n_stays_ge2_wt_kept
FROM f0e_hosp
CROSS JOIN (VALUES (0.6), (0.7), (0.8), (0.9)) AS t(thr)
WHERE n_stays >= 50
  AND frac_days_in >= thr
  AND frac_days_uo >= thr
GROUP BY thr
ORDER BY thr;

-- ---------- E5. 去重：区分真实称重与重复录入（与 MIMIC 01b 同口径） ----------
-- E5a. 每天录入几次
SELECT n_per_day, COUNT(*) AS n_patient_days
FROM (SELECT patientunitstayid, FLOOR(offset_min / 1440.0) AS d, LEAST(COUNT(*), 6) AS n_per_day
      FROM f0e_wt WHERE offset_min >= 0 GROUP BY 1, 2) x
GROUP BY 1 ORDER BY 1;

-- E5b. A: 每 ICU 日第一条；B: 只保留数值变化
DROP TABLE IF EXISTS f0e_ev;
CREATE TEMP TABLE f0e_ev AS
SELECT 'A_first_per_day'::text AS series, patientunitstayid, hospitalid, offset_min, wt_kg
FROM (SELECT DISTINCT ON (patientunitstayid, FLOOR(offset_min / 1440.0)) *
      FROM f0e_wt WHERE offset_min >= 0
      ORDER BY patientunitstayid, FLOOR(offset_min / 1440.0), offset_min) a
UNION ALL
SELECT 'B_value_change', patientunitstayid, hospitalid, offset_min, wt_kg
FROM (SELECT w.*, LAG(wt_kg) OVER (PARTITION BY patientunitstayid ORDER BY offset_min) AS prev
      FROM f0e_wt w WHERE offset_min >= 0) b
WHERE prev IS NULL OR wt_kg <> prev;

DROP TABLE IF EXISTS f0e_ev_pairs;
CREATE TEMP TABLE f0e_ev_pairs AS
SELECT x.*, (t2 - t1) / 60.0 AS gap_h
FROM (
  SELECT series, patientunitstayid, hospitalid,
         LAG(offset_min) OVER (PARTITION BY series, patientunitstayid ORDER BY offset_min) AS t1, offset_min AS t2,
         LAG(wt_kg)      OVER (PARTITION BY series, patientunitstayid ORDER BY offset_min) AS wt1, wt_kg AS wt2
  FROM f0e_ev
) x
WHERE t1 IS NOT NULL;

SELECT e.series,
       (SELECT COUNT(*) FROM (SELECT patientunitstayid FROM f0e_ev WHERE series = e.series
                              GROUP BY 1 HAVING COUNT(*) >= 2) z)          AS n_stays_ge2,
       COUNT(*)                                                             AS n_pairs,
       ROUND(percentile_cont(0.25) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p25_h,
       ROUND(percentile_cont(0.50) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p50_h,
       ROUND(percentile_cont(0.75) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS p75_h,
       ROUND(100.0 * AVG((gap_h BETWEEN 12 AND 36)::int), 1)                AS pct_12_36,
       ROUND(100.0 * AVG((gap_h BETWEEN 18 AND 30)::int), 1)                AS pct_18_30,
       COUNT(DISTINCT patientunitstayid) FILTER (WHERE gap_h BETWEEN 12 AND 36) AS n_stays_with_12_36_pair,
       COUNT(DISTINCT hospitalid) FILTER (WHERE gap_h BETWEEN 12 AND 36)    AS n_hosp_with_12_36_pair,
       ROUND(100.0 * AVG((wt1 = wt2)::int), 1)                              AS pct_identical_to_prev,
       ROUND(100.0 * AVG((ABS(wt2 - wt1) > 5 OR ABS(wt2 - wt1) > 0.10 * wt1)::int)
             FILTER (WHERE gap_h <= 36), 1)                                 AS pct_jump_le36h
FROM f0e_ev_pairs e
GROUP BY e.series;

-- E5c. 有新称重的 ICU 日比例
WITH days AS (
  SELECT c.patientunitstayid, gs.d AS icu_day
  FROM f0e_cohort c
  CROSS JOIN LATERAL generate_series(0, FLOOR(c.los_h / 24)::int - 1) AS gs(d)
),
ev AS (SELECT DISTINCT patientunitstayid, FLOOR(offset_min / 1440.0)::int AS icu_day
       FROM f0e_ev WHERE series = 'B_value_change')
SELECT COUNT(*) AS n_patient_days,
       ROUND(100.0 * COUNT(ev.patientunitstayid) / COUNT(*), 1) AS pct_days_with_new_weight
FROM days d LEFT JOIN ev USING (patientunitstayid, icu_day);

-- E5d. 同时满足"出入量完整（阈值0.8）"且有 12–36h 配对的患者数
SELECT COUNT(DISTINCT p.patientunitstayid) AS n_stays_12_36_in_complete_hosp,
       COUNT(DISTINCT p.hospitalid)        AS n_hosp
FROM f0e_ev_pairs p
JOIN f0e_hosp h USING (hospitalid)
WHERE p.series = 'A_first_per_day' AND p.gap_h BETWEEN 12 AND 36
  AND h.n_stays >= 50 AND h.frac_days_in >= 0.8 AND h.frac_days_uo >= 0.8;

