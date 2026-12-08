-- =====================================================================
-- 方向F 第二层（MIMIC-IV）：患者日数据表 fluidf.pt_day
--   单位：ICU 日 d（入科后 [24d, 24d+24) 小时），只取完整的 24h 日，d = 0–13
--   结局：当日是否记录每日体重（224639）；另给"当日为新测值"（与上一次记录值不同）
--   当日时变因素：有创通气、血管活性药、CRRT、袢利尿剂、当日最高 24h SOFA
-- 依赖：layer1/01_build_pairs.sql、02_covariates.sql
-- =====================================================================

DROP TABLE IF EXISTS fluidf.pt_day;
CREATE TABLE fluidf.pt_day AS
WITH days AS (
  SELECT c.stay_id, gs.d AS icu_day,
         c.intime + gs.d * INTERVAL '24 hours'       AS d_start,
         c.intime + (gs.d + 1) * INTERVAL '24 hours' AS d_end
  FROM fluidf.cohort c
  CROSS JOIN LATERAL generate_series(0, LEAST(FLOOR(c.los_h / 24)::int - 1, 13)) AS gs(d)
),
wt AS (
  SELECT stay_id, icu_day, wt_kg,
         LAG(wt_kg) OVER (PARTITION BY stay_id ORDER BY charttime) AS prev_wt
  FROM fluidf.wt_events
),
vent AS (
  SELECT DISTINCT d.stay_id, d.icu_day
  FROM days d JOIN mimiciv_derived.ventilation v
    ON v.stay_id = d.stay_id AND v.starttime < d.d_end AND v.endtime > d.d_start
  WHERE v.ventilation_status IN ('InvasiveVent', 'Tracheostomy')
),
vaso AS (
  SELECT DISTINCT d.stay_id, d.icu_day
  FROM days d JOIN mimiciv_derived.vasoactive_agent va
    ON va.stay_id = d.stay_id AND va.starttime < d.d_end AND va.endtime > d.d_start
  WHERE COALESCE(va.norepinephrine, va.epinephrine, va.vasopressin, va.phenylephrine, va.dopamine) IS NOT NULL
),
crrt AS (
  SELECT DISTINCT d.stay_id, d.icu_day
  FROM days d JOIN mimiciv_derived.crrt r
    ON r.stay_id = d.stay_id AND r.charttime >= d.d_start AND r.charttime < d.d_end
),
loop_in AS (
  SELECT stay_id, starttime, endtime FROM mimiciv_icu.inputevents
  WHERE itemid IN (221794, 228340, 229639)
),
loop AS (
  SELECT DISTINCT d.stay_id, d.icu_day
  FROM days d JOIN loop_in l ON l.stay_id = d.stay_id AND l.starttime < d.d_end AND l.endtime > d.d_start
),
sofa AS (
  SELECT d.stay_id, d.icu_day, MAX(s.sofa_24hours) AS sofa_day
  FROM days d JOIN mimiciv_derived.sofa s
    ON s.stay_id = d.stay_id AND s.endtime > d.d_start AND s.endtime <= d.d_end
  GROUP BY 1, 2
)
SELECT d.stay_id, d.icu_day,
       (w.stay_id IS NOT NULL)                                   AS weighed,
       (w.stay_id IS NOT NULL AND (w.prev_wt IS NULL OR w.wt_kg <> w.prev_wt)) AS weighed_new,
       (vent.stay_id IS NOT NULL) AS vent, (vaso.stay_id IS NOT NULL) AS vaso,
       (crrt.stay_id IS NOT NULL) AS crrt, (loop.stay_id IS NOT NULL) AS loop_diuretic,
       sofa.sofa_day,
       pc.age, pc.gender, pc.first_careunit, pc.surgical, pc.bmi, pc.sofa_d1, pc.death_28d, pc.los_h,
       ch.charlson_comorbidity_index AS charlson, COALESCE(s3.sepsis3, false) AS sepsis3
FROM days d
JOIN fluidf.pt_cov pc ON pc.stay_id = d.stay_id
LEFT JOIN wt   w    ON w.stay_id = d.stay_id AND w.icu_day = d.icu_day
LEFT JOIN vent      ON vent.stay_id = d.stay_id AND vent.icu_day = d.icu_day
LEFT JOIN vaso      ON vaso.stay_id = d.stay_id AND vaso.icu_day = d.icu_day
LEFT JOIN crrt      ON crrt.stay_id = d.stay_id AND crrt.icu_day = d.icu_day
LEFT JOIN loop      ON loop.stay_id = d.stay_id AND loop.icu_day = d.icu_day
LEFT JOIN sofa      ON sofa.stay_id = d.stay_id AND sofa.icu_day = d.icu_day
LEFT JOIN mimiciv_derived.charlson ch ON ch.hadm_id = pc.hadm_id
LEFT JOIN mimiciv_derived.sepsis3 s3 ON s3.stay_id = d.stay_id;

SELECT COUNT(*) AS n_days, COUNT(DISTINCT stay_id) AS n_stays,
       ROUND(100.0 * AVG(weighed::int), 1) AS pct_weighed, ROUND(100.0 * AVG(weighed_new::int), 1) AS pct_new,
       ROUND(100.0 * AVG(vent::int), 1) AS pct_vent, ROUND(100.0 * AVG(crrt::int), 1) AS pct_crrt,
       ROUND(100.0 * AVG((sofa_day IS NULL)::int), 1) AS pct_sofa_missing
FROM fluidf.pt_day;
