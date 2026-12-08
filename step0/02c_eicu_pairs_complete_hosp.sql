-- =====================================================================
-- eICU：出入量完整医院中的称重配对数（补充第0步）
-- 前半部分与 02b_eicu_step0_local.sql 相同（队列、体重、CRRT、医院完整度、去重称重事件）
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


-- Q5c. CRRT 患者中，dialysistotal 字段 / 透析 cellpath 的覆盖率与符号
DROP TABLE IF EXISTS f0e_crrt;
CREATE TEMP TABLE f0e_crrt AS
SELECT DISTINCT t.patientunitstayid
FROM public.treatment t
JOIN f0e_cohort c USING (patientunitstayid)
WHERE t.treatmentstring ~* '(c v v h|cvvh|crrt|scuf|ultrafiltration)';   -- 按 Q5a 结果核对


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


-- P1. 不同完整度阈值下：患者数、12–36h 配对数（去重序列 A），以及排除 CRRT 后的数
SELECT t.thr,
       COUNT(DISTINCT h.hospitalid)                                                     AS n_hosp,
       COUNT(DISTINCT p.patientunitstayid)                                              AS n_stays_with_pair,
       COUNT(*)                                                                         AS n_pairs_12_36,
       COUNT(DISTINCT p.patientunitstayid) FILTER (WHERE cr.patientunitstayid IS NULL)  AS n_stays_no_crrt,
       COUNT(*) FILTER (WHERE cr.patientunitstayid IS NULL)                             AS n_pairs_no_crrt,
       COUNT(*) FILTER (WHERE cr.patientunitstayid IS NULL AND p.gap_h BETWEEN 18 AND 30) AS n_pairs_18_30_no_crrt,
       ROUND(COUNT(*)::numeric / NULLIF(COUNT(DISTINCT p.patientunitstayid), 0), 2)    AS mean_pairs_per_stay
FROM (VALUES (0.6), (0.7), (0.8), (0.9)) AS t(thr)
JOIN f0e_hosp h ON h.n_stays >= 50 AND h.frac_days_in >= t.thr AND h.frac_days_uo >= t.thr
JOIN f0e_ev_pairs p ON p.hospitalid = h.hospitalid
                   AND p.series = 'A_first_per_day' AND p.gap_h BETWEEN 12 AND 36
LEFT JOIN f0e_crrt cr USING (patientunitstayid)
GROUP BY t.thr
ORDER BY t.thr;

-- P2. 主分析阈值 0.8：累积分析可用的患者数（第 3 天、第 7 天有体重，且入科体重有效）
WITH keep AS (
  SELECT c.patientunitstayid, c.admissionweight
  FROM f0e_cohort c
  JOIN f0e_hosp h USING (hospitalid)
  WHERE h.n_stays >= 50 AND h.frac_days_in >= 0.8 AND h.frac_days_uo >= 0.8
    AND c.patientunitstayid NOT IN (SELECT patientunitstayid FROM f0e_crrt)
),
d AS (
  SELECT patientunitstayid, FLOOR(offset_min / 1440.0)::int AS icu_day
  FROM f0e_ev WHERE series = 'A_first_per_day'
)
SELECT COUNT(DISTINCT k.patientunitstayid)                                                 AS n_stays_kept,
       COUNT(DISTINCT k.patientunitstayid) FILTER (WHERE d.icu_day = 2)                    AS n_with_day3_weight,
       COUNT(DISTINCT k.patientunitstayid) FILTER (WHERE d.icu_day = 6)                    AS n_with_day7_weight,
       COUNT(DISTINCT k.patientunitstayid) FILTER (WHERE d.icu_day = 2
                                                     AND k.admissionweight BETWEEN 30 AND 250) AS n_day3_with_adm_wt
FROM keep k
LEFT JOIN d USING (patientunitstayid);

