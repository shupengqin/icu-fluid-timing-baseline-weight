-- =====================================================================
-- 方向F 第二层（eICU）：患者日数据表 fluidf.pt_day
--   与 MIMIC 同口径；严重度为 APACHE IVa（不随时间变化）。
--   人群：所有医院（cohort_all，LOS ≥ 48h，成人）——"谁被称重"不依赖出入量是否完整，
--   并标记出入量完整医院，便于对照。
-- 依赖：eicu/01_build.sql
-- =====================================================================

-- 全部医院的护理称重事件（01_build.sql 只为完整医院建了 wt_events）
DROP TABLE IF EXISTS fluidf.wt_events_all;
CREATE TABLE fluidf.wt_events_all AS
WITH raw AS (
  SELECT DISTINCT ON (patientunitstayid, off) *
  FROM (
    SELECT io.patientunitstayid, io.intakeoutputoffset AS off,
           CASE WHEN io.cellpath ILIKE '%(lb)%' THEN io.cellvaluenumeric * 0.453592 ELSE io.cellvaluenumeric END AS wt_kg
    FROM public.intakeoutput io JOIN fluidf.cohort_all c USING (patientunitstayid)
    WHERE io.cellpath ILIKE '%Bodyweight%' AND io.cellvaluenumeric IS NOT NULL
      AND io.intakeoutputoffset BETWEEN 0 AND c.unitdischargeoffset
  ) x
  WHERE wt_kg BETWEEN 30 AND 250
  ORDER BY patientunitstayid, off, wt_kg
)
SELECT DISTINCT ON (patientunitstayid, FLOOR(off / 1440.0))
       patientunitstayid, off, wt_kg, FLOOR(off / 1440.0)::int AS icu_day
FROM raw
ORDER BY patientunitstayid, FLOOR(off / 1440.0), off;

DROP TABLE IF EXISTS fluidf.pt_day;
CREATE TABLE fluidf.pt_day AS
WITH base AS (
  SELECT c.* FROM fluidf.cohort_all c WHERE c.age >= 18
),
days AS (
  SELECT b.patientunitstayid, gs.d AS icu_day, gs.d * 1440 AS d_start, (gs.d + 1) * 1440 AS d_end
  FROM base b CROSS JOIN LATERAL generate_series(0, LEAST(FLOOR(b.unitdischargeoffset / 1440.0)::int - 1, 13)) gs(d)
),
wt AS (
  SELECT patientunitstayid, icu_day, wt_kg,
         LAG(wt_kg) OVER (PARTITION BY patientunitstayid ORDER BY off) AS prev_wt
  FROM fluidf.wt_events_all
),
vent_tx AS (
  SELECT t.patientunitstayid, t.treatmentoffset AS off FROM public.treatment t JOIN base USING (patientunitstayid)
  WHERE t.treatmentstring ILIKE 'pulmonary|ventilation and oxygenation|mechanical ventilation%'
),
vent AS (SELECT DISTINCT d.patientunitstayid, d.icu_day FROM days d JOIN vent_tx v
         ON v.patientunitstayid = d.patientunitstayid AND v.off >= d.d_start AND v.off < d.d_end),
vaso_tx AS (
  SELECT i.patientunitstayid, i.infusionoffset AS off FROM public.infusiondrug i JOIN base USING (patientunitstayid)
  WHERE i.drugname ~* '(norepinephrine|levophed|epinephrine|vasopressin|phenylephrine|neo-synephrine|dopamine)'
),
vaso AS (SELECT DISTINCT d.patientunitstayid, d.icu_day FROM days d JOIN vaso_tx v
         ON v.patientunitstayid = d.patientunitstayid AND v.off >= d.d_start AND v.off < d.d_end),
dial_tx AS (
  SELECT t.patientunitstayid, t.treatmentoffset AS off FROM public.treatment t JOIN base USING (patientunitstayid)
  WHERE t.treatmentstring ~* '(c v v h|cvvh|crrt|scuf|ultrafiltration|c a v h|sled|hemodialysis)'
  UNION ALL
  SELECT io.patientunitstayid, io.intakeoutputoffset FROM public.intakeoutput io JOIN base USING (patientunitstayid)
  WHERE io.dialysistotal <> 0
),
crrt AS (SELECT DISTINCT d.patientunitstayid, d.icu_day FROM days d JOIN dial_tx v
         ON v.patientunitstayid = d.patientunitstayid AND v.off >= d.d_start AND v.off < d.d_end),
loop_tx AS (
  SELECT m.patientunitstayid, m.drugstartoffset AS s, GREATEST(m.drugstopoffset, m.drugstartoffset) AS e
  FROM public.medication m JOIN base USING (patientunitstayid)
  WHERE m.drugname ~* '(furosemide|lasix|bumetanide|bumex|torsemide)' AND COALESCE(m.drugordercancelled, 'No') <> 'Yes'
  UNION ALL
  SELECT i.patientunitstayid, i.infusionoffset, i.infusionoffset FROM public.infusiondrug i JOIN base USING (patientunitstayid)
  WHERE i.drugname ~* '(furosemide|lasix|bumetanide)'
),
loop AS (SELECT DISTINCT d.patientunitstayid, d.icu_day FROM days d JOIN loop_tx l
         ON l.patientunitstayid = d.patientunitstayid AND l.s < d.d_end AND l.e >= d.d_start),
apache AS (
  SELECT patientunitstayid, MAX(apachescore) AS apache FROM public.apachepatientresult
  WHERE apacheversion = 'IVa' AND apachescore > 0 GROUP BY 1
),
hosp_ok AS (SELECT hospitalid FROM fluidf.hosp WHERE n_stays >= 50 AND f_in >= 0.8 AND f_uo >= 0.8)
SELECT d.patientunitstayid, d.icu_day,
       (w.patientunitstayid IS NOT NULL) AS weighed,
       (w.patientunitstayid IS NOT NULL AND (w.prev_wt IS NULL OR w.wt_kg <> w.prev_wt)) AS weighed_new,
       (vent.patientunitstayid IS NOT NULL) AS vent, (vaso.patientunitstayid IS NOT NULL) AS vaso,
       (crrt.patientunitstayid IS NOT NULL) AS crrt, (loop.patientunitstayid IS NOT NULL) AS loop_diuretic,
       b.hospitalid, (b.hospitalid IN (SELECT hospitalid FROM hosp_ok)) AS complete_hosp,
       b.age, b.gender, b.unittype, b.los_h,
       (b.unitadmitsource IN ('Operating Room', 'Recovery Room', 'PACU')) AS surgical,
       (b.apacheadmissiondx ILIKE '%sepsis%') AS sepsis,
       CASE WHEN b.admissionheight BETWEEN 120 AND 220 AND b.admissionweight BETWEEN 30 AND 250
            THEN b.admissionweight / (b.admissionheight / 100.0) ^ 2 END AS bmi,
       a.apache,
       (b.hospitaldischargestatus = 'Expired' AND b.hospitaldischargeoffset <= 40320) AS death_28d
FROM days d
JOIN base b ON b.patientunitstayid = d.patientunitstayid
LEFT JOIN wt w     ON w.patientunitstayid = d.patientunitstayid AND w.icu_day = d.icu_day
LEFT JOIN vent     ON vent.patientunitstayid = d.patientunitstayid AND vent.icu_day = d.icu_day
LEFT JOIN vaso     ON vaso.patientunitstayid = d.patientunitstayid AND vaso.icu_day = d.icu_day
LEFT JOIN crrt     ON crrt.patientunitstayid = d.patientunitstayid AND crrt.icu_day = d.icu_day
LEFT JOIN loop     ON loop.patientunitstayid = d.patientunitstayid AND loop.icu_day = d.icu_day
LEFT JOIN apache a ON a.patientunitstayid = d.patientunitstayid;

SELECT COUNT(*) AS n_days, COUNT(DISTINCT patientunitstayid) AS n_stays, COUNT(DISTINCT hospitalid) AS n_hosp,
       ROUND(100.0 * AVG(weighed::int), 1) AS pct_weighed, ROUND(100.0 * AVG(weighed_new::int), 1) AS pct_new,
       COUNT(DISTINCT hospitalid) FILTER (WHERE weighed) AS n_hosp_any_weight,
       ROUND(100.0 * AVG(vent::int), 1) AS pct_vent, ROUND(100.0 * AVG(crrt::int), 1) AS pct_crrt
FROM fluidf.pt_day;
