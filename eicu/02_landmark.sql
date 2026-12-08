-- =====================================================================
-- 方向F eICU：第 3 天 landmark 队列与协变量（依赖 01_build.sql）
--   纳入：完整医院、ICU LOS ≥ 72h、72h 时未死亡、admissionweight 30–250 kg
--   严重度：APACHE IVa 评分（eICU 无现成 SOFA）
-- =====================================================================

DROP TABLE IF EXISTS fluidf.lm_cov;
CREATE TABLE fluidf.lm_cov AS
WITH base AS (
  SELECT c.*
  FROM fluidf.cohort c
  WHERE c.unitdischargeoffset >= 4320
    AND c.admissionweight BETWEEN 30 AND 250
    AND NOT (c.hospitaldischargestatus = 'Expired' AND c.hospitaldischargeoffset <= 4320)
),
apache AS (
  SELECT patientunitstayid, MAX(apachescore) AS apache
  FROM public.apachepatientresult WHERE apacheversion = 'IVa' AND apachescore > 0 GROUP BY 1
),
aps AS (
  SELECT patientunitstayid, MAX(intubated) AS intubated_d1 FROM public.apacheapsvar GROUP BY 1
),
vaso AS (
  SELECT DISTINCT i.patientunitstayid
  FROM public.infusiondrug i JOIN base USING (patientunitstayid)
  WHERE i.drugname ~* '(norepinephrine|levophed|epinephrine|vasopressin|phenylephrine|neo-synephrine|dopamine)'
    AND i.infusionoffset BETWEEN 0 AND 4320
),
labs AS (
  SELECT l.patientunitstayid,
         MAX(l.labresult) FILTER (WHERE l.labname = 'lactate')    AS lactate_max,
         MAX(l.labresult) FILTER (WHERE l.labname = 'creatinine') AS creatinine_max,
         MIN(l.labresult) FILTER (WHERE l.labname = 'albumin')    AS albumin_min
  FROM public.lab l JOIN base USING (patientunitstayid)
  WHERE l.labresultoffset BETWEEN -360 AND 1440 AND l.labname IN ('lactate', 'creatinine', 'albumin')
  GROUP BY 1
)
SELECT b.patientunitstayid, b.hospitalid, b.unittype, b.age, b.gender,
       b.admissionweight AS adm_wt_kg,
       CASE WHEN b.admissionheight BETWEEN 120 AND 220
            THEN b.admissionweight / (b.admissionheight / 100.0) ^ 2 END AS bmi,
       (b.unitadmitsource IN ('Operating Room', 'Recovery Room', 'PACU')) AS surgical,
       (b.apacheadmissiondx ILIKE '%sepsis%') AS sepsis,
       a.apache,
       (COALESCE(aps.intubated_d1, 0) = 1
        OR EXISTS (SELECT 1 FROM fluidf.vent_tx v WHERE v.patientunitstayid = b.patientunitstayid AND v.off < 4320)) AS vent72,
       (vaso.patientunitstayid IS NOT NULL) AS vaso72,
       (EXISTS (SELECT 1 FROM fluidf.crrt_tx r WHERE r.patientunitstayid = b.patientunitstayid AND r.off < 4320)
        OR EXISTS (SELECT 1 FROM fluidf.io_offsets o WHERE o.patientunitstayid = b.patientunitstayid
                     AND o.off BETWEEN 0 AND 4320 AND o.dial_ml <> 0)) AS crrt72,
       EXISTS (SELECT 1 FROM fluidf.loop_tx l WHERE l.patientunitstayid = b.patientunitstayid AND l.off_start < 4320) AS loop72,
       lb.lactate_max, lb.creatinine_max, lb.albumin_min,
       (b.hospitaldischargestatus = 'Expired' AND b.hospitaldischargeoffset <= 40320) AS death_28d,
       CASE WHEN b.hospitaldischargestatus = 'Expired' THEN b.hospitaldischargeoffset END AS death_off,
       io.net_ml AS net72_ml, io.no_input_rows AS no_input72, io.no_output_rows AS no_output72,
       w3.wt_kg AS wt_d3, w0.wt_kg AS wt0,
       io0.net_ml AS net0_ml, io0.no_input_rows AS no_in0, io0.no_output_rows AS no_out0
FROM base b
LEFT JOIN apache a ON a.patientunitstayid = b.patientunitstayid
LEFT JOIN aps ON aps.patientunitstayid = b.patientunitstayid
LEFT JOIN vaso ON vaso.patientunitstayid = b.patientunitstayid
LEFT JOIN labs lb ON lb.patientunitstayid = b.patientunitstayid
LEFT JOIN fluidf.win_io io  ON io.wtype = 'lm72'    AND io.wid = b.patientunitstayid
LEFT JOIN fluidf.win_io io0 ON io0.wtype = 'cum0_d3' AND io0.wid = b.patientunitstayid
LEFT JOIN fluidf.wt_events w3 ON w3.patientunitstayid = b.patientunitstayid AND w3.icu_day = 2
LEFT JOIN fluidf.wt_events w0 ON w0.patientunitstayid = b.patientunitstayid AND w0.icu_day = 0;

SELECT COUNT(*) AS n_landmark, COUNT(wt_d3) AS n_weighed_d3, COUNT(wt0) FILTER (WHERE wt_d3 IS NOT NULL) AS n_d0_and_d3,
       COUNT(DISTINCT hospitalid) AS n_hosp, ROUND(100.0 * AVG(death_28d::int), 1) AS mort28,
       ROUND(100.0 * AVG((apache IS NULL)::int), 1) AS pct_no_apache,
       ROUND(100.0 * AVG((no_input72 OR no_output72)::int), 1) AS pct_incomplete_io
FROM fluidf.lm_cov;
