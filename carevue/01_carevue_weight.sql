-- =====================================================================
-- MIMIC-III CareVue（2001–2008）第三队列：入科体重可靠性与每日体重覆盖
--   成人（≥18 岁）、每人首次 ICU、LOS ≥ 48h、仅 CareVue 来源
--   入科体重 762 Admit Wt；每日体重 763 Daily Weight（kg）
--   与 MIMIC-IV 主分析同口径：30–250 kg，每个 ICU 日取第一条
-- =====================================================================

DROP TABLE IF EXISTS cv_cohort;
CREATE TEMP TABLE cv_cohort AS
SELECT i.subject_id, i.hadm_id, i.icustay_id, i.intime, i.outtime, i.first_careunit,
       EXTRACT(EPOCH FROM (i.outtime - i.intime)) / 3600.0 AS los_h
FROM (SELECT *, ROW_NUMBER() OVER (PARTITION BY subject_id ORDER BY intime) rn FROM mimiciii.icustays) i
JOIN mimiciii.patients p USING (subject_id)
WHERE i.rn = 1 AND i.dbsource = 'carevue'
  AND i.outtime - i.intime >= INTERVAL '48 hours'
  AND EXTRACT(EPOCH FROM (i.intime - p.dob)) / (365.25 * 86400) >= 18;

DROP TABLE IF EXISTS cv_dw;
CREATE TEMP TABLE cv_dw AS
SELECT DISTINCT ON (c.icustay_id, FLOOR(EXTRACT(EPOCH FROM (ce.charttime - c.intime)) / 86400))
       c.icustay_id, ce.charttime, ce.valuenum AS kg,
       FLOOR(EXTRACT(EPOCH FROM (ce.charttime - c.intime)) / 86400)::int AS d
FROM cv_cohort c JOIN mimiciii.chartevents ce ON ce.icustay_id = c.icustay_id
WHERE ce.itemid = 763 AND ce.valuenum BETWEEN 30 AND 250
  AND ce.charttime BETWEEN c.intime AND c.outtime
ORDER BY c.icustay_id, FLOOR(EXTRACT(EPOCH FROM (ce.charttime - c.intime)) / 86400), ce.charttime;

DROP TABLE IF EXISTS cv_aw;
CREATE TEMP TABLE cv_aw AS
SELECT DISTINCT ON (c.icustay_id) c.icustay_id, ce.charttime, ce.valuenum AS aw
FROM cv_cohort c JOIN mimiciii.chartevents ce ON ce.icustay_id = c.icustay_id
WHERE ce.itemid = 762 AND ce.valuenum BETWEEN 30 AND 250
ORDER BY c.icustay_id, ce.charttime;

-- 1. 队列与体重覆盖
SELECT (SELECT COUNT(*) FROM cv_cohort)                                         AS n_adult_first_stays_48h,
       (SELECT COUNT(*) FROM cv_aw)                                             AS n_with_adm_wt,
       (SELECT COUNT(*) FROM (SELECT icustay_id FROM cv_dw GROUP BY 1 HAVING COUNT(*) >= 2) x) AS n_ge2_daily,
       (SELECT ROUND(100.0 * COUNT(*) / NULLIF((SELECT SUM(FLOOR(los_h / 24)) FROM cv_cohort), 0), 1)
          FROM cv_dw d JOIN cv_cohort c USING (icustay_id) WHERE d.d < FLOOR(c.los_h / 24)) AS pct_icu_days_weighed;

-- 2. 入科体重 vs 第 0 天首次实测体重
SELECT COUNT(*) AS n,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY EXTRACT(EPOCH FROM (d.charttime - a.charttime)) / 3600)::numeric, 1) AS med_gap_h,
       ROUND(100.0 * AVG((ABS(d.kg - a.aw) < 0.05)::int), 1) AS pct_identical,
       ROUND(100.0 * AVG((ABS(d.kg - a.aw) > 2)::int), 1)    AS pct_gt2kg,
       ROUND(100.0 * AVG((ABS(d.kg - a.aw) > 5)::int), 1)    AS pct_gt5kg,
       ROUND(AVG(d.kg - a.aw)::numeric, 2)                   AS mean_diff,
       ROUND(STDDEV(d.kg - a.aw)::numeric, 2)                AS sd_diff,
       ROUND(100.0 * AVG((a.aw = ROUND(a.aw))::int), 1)      AS pct_adm_integer,
       ROUND(100.0 * AVG((ABS(d.kg - ROUND(d.kg)) < 0.01)::int), 1) AS pct_d0_integer
FROM cv_aw a JOIN cv_dw d ON d.icustay_id = a.icustay_id AND d.d = 0;

-- 3. 相邻日称重配对（12–36h）与复制前值
WITH p AS (
  SELECT icustay_id, kg - LAG(kg) OVER w AS dkg,
         EXTRACT(EPOCH FROM (charttime - LAG(charttime) OVER w)) / 3600 AS gap_h
  FROM cv_dw WINDOW w AS (PARTITION BY icustay_id ORDER BY charttime)
)
SELECT COUNT(*) AS n_pairs_12_36, COUNT(DISTINCT icustay_id) AS n_stays,
       ROUND(100.0 * AVG((dkg = 0)::int), 1) AS pct_identical,
       ROUND(100.0 * AVG((ABS(dkg) > 5)::int), 1) AS pct_jump_gt5kg
FROM p WHERE gap_h BETWEEN 12 AND 36;

-- 4. CareVue 入量记录：amount / rate 的可用性（按单位）
SELECT ie.amountuom, ie.rateuom IS NOT NULL AS has_rate,
       COUNT(*) AS n_rows, COUNT(DISTINCT ie.icustay_id) AS n_stays,
       ROUND(100.0 * AVG((ie.amount IS NOT NULL)::int), 1) AS pct_amount_present
FROM mimiciii.inputevents_cv ie
WHERE ie.icustay_id IN (SELECT icustay_id FROM cv_cohort)
GROUP BY 1, 2 ORDER BY n_rows DESC LIMIT 12;
