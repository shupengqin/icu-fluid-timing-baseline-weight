-- =====================================================================
-- SICdb 1.0.8：72 h landmark 队列，出入量按 ICU 入科后固定窗口切分（SICdb 无重复实测体重）
--   时间零点 = cases.icuoffset（秒，相对病例入院）；所有 offset 单位为秒
--   纳入：每名患者首个病例、ICU 停留 ≥ 72 h、72 h 时存活、入科体重 30–250 kg、年龄 ≥ 18
--   入量：data_float_h 2200 FluidPerHour（与 medication 中 Fluid/ml 合计 r = 0.996）
--   出量：725 尿量、726 胃管、2309–2321 各引流、2022 CRRT 脱水
--   窗口：[0, 6h)、[0, 12h)、[0, 72h)，按小时记录的起始 offset 归属
--   结局：入科后 28 天内死亡（offsetofdeath 含院外死亡）
-- =====================================================================
CREATE SCHEMA IF NOT EXISTS fluidf;

DROP TABLE IF EXISTS fluidf.lm_cohort;
CREATE TABLE fluidf.lm_cohort AS
SELECT caseid, patientid, icuoffset AS t0, weightonadmission / 1000.0 AS adm_wt_kg,
       heightonadmission AS height_cm, ageonadmission AS age, (sex = 735) AS male, saps3,
       (admissionformhassepsis = 740) AS sepsis, hospitalunit,
       admissionurgency, surgicalsite, offsetofdeath,
       -- 有手术记录：心脏手术附加数据，或病例在入 ICU 前已开始（含前置手术，见 SICdb 文档 TimeOfStay 定义）
       (heartsurgerybeginoffset IS NOT NULL OR icuoffset > 0) AS surgery_record,
       (offsetofdeath IS NOT NULL AND offsetofdeath <= icuoffset + 28 * 86400) AS death_28d
FROM (
  SELECT c.*, ROW_NUMBER() OVER (PARTITION BY patientid ORDER BY admissionyear, offsetafterfirstadmission, caseid) AS rn
  FROM sicdb.cases c
) s
WHERE rn = 1
  AND timeofstay - icuoffset >= 72 * 3600
  AND (offsetofdeath IS NULL OR offsetofdeath > icuoffset + 72 * 3600)
  AND weightonadmission BETWEEN 30000 AND 250000
  AND ageonadmission >= 18;
CREATE INDEX ON fluidf.lm_cohort (caseid);

DROP TABLE IF EXISTS fluidf.lm_io;
CREATE TABLE fluidf.lm_io AS
WITH f AS (
  SELECT f.caseid, f.dataid, f.val, (f."offset" - c.t0) / 3600.0 AS h
  FROM sicdb.data_float_h_sub f
  JOIN fluidf.lm_cohort c USING (caseid)
  WHERE f."offset" >= c.t0 AND f."offset" < c.t0 + 72 * 3600
    AND (f.dataid IN (2200, 725, 726, 2022) OR f.dataid BETWEEN 2309 AND 2321)
    AND f.val IS NOT NULL
)
SELECT c.caseid,
       COALESCE(SUM(f.val) FILTER (WHERE f.dataid = 2200), 0) AS in72_ml,
       COALESCE(SUM(f.val) FILTER (WHERE f.dataid <> 2200), 0) AS out72_ml,
       COALESCE(SUM(CASE WHEN f.dataid = 2200 THEN f.val ELSE -f.val END) FILTER (WHERE f.h < 6), 0)  AS net6_ml,
       COALESCE(SUM(CASE WHEN f.dataid = 2200 THEN f.val ELSE -f.val END) FILTER (WHERE f.h < 12), 0) AS net12_ml,
       COALESCE(SUM(CASE WHEN f.dataid = 2200 THEN f.val ELSE -f.val END), 0) AS net72_ml,
       NOT COALESCE(BOOL_OR(f.dataid = 2200 AND f.val > 0), false) AS no_input72,
       NOT COALESCE(BOOL_OR(f.dataid = 725), false) AS no_output72,
       COALESCE(BOOL_OR(f.dataid = 2022 AND f.val > 0), false) AS crrt72
FROM fluidf.lm_cohort c
LEFT JOIN f USING (caseid)
GROUP BY c.caseid;

DROP TABLE IF EXISTS fluidf.lm_cov;
CREATE TABLE fluidf.lm_cov AS
WITH vent AS (
  SELECT DISTINCT r.caseid FROM sicdb.data_range r JOIN fluidf.lm_cohort c USING (caseid)
  WHERE r.dataid IN (720, 3041) AND r."offset" < c.t0 + 72 * 3600 AND COALESCE(r.offsetend, r."offset") >= c.t0
),
meds AS (
  SELECT m.caseid,
         BOOL_OR(m.drugid IN (1562, 1550, 1502)) AS vaso72,
         BOOL_OR(m.drugid IN (1417, 1654)) AS loop72
  FROM sicdb.medication m JOIN fluidf.lm_cohort c USING (caseid)
  WHERE m.drugid IN (1562, 1550, 1502, 1417, 1654)
    AND m."offset" < c.t0 + 72 * 3600 AND COALESCE(m.offsetdrugend, m."offset") >= c.t0
  GROUP BY 1
),
labs AS (
  SELECT l.caseid,
         MAX(l.val) FILTER (WHERE l.labid IN (454, 465, 657)) AS lactate_max,
         MAX(l.val) FILTER (WHERE l.labid IN (367, 368))      AS creatinine_max,
         MIN(CASE WHEN l.labid = 287 THEN l.val WHEN l.labid = 171 THEN l.val / 10 END) AS albumin_min  -- g/dL; 287 serum albumin (g/dL), 171 albumin (g/L)
  FROM sicdb.lab_sub l JOIN fluidf.lm_cohort c USING (caseid)
  WHERE l."offset" BETWEEN c.t0 - 6 * 3600 AND c.t0 + 24 * 3600
  GROUP BY 1
)
SELECT c.*, io.in72_ml, io.out72_ml, io.net6_ml, io.net12_ml, io.net72_ml, io.no_input72, io.no_output72, io.crrt72,
       (v.caseid IS NOT NULL) AS vent72, COALESCE(m.vaso72, false) AS vaso72, COALESCE(m.loop72, false) AS loop72,
       lb.lactate_max, lb.creatinine_max, lb.albumin_min,
       CASE WHEN c.height_cm BETWEEN 120 AND 220 THEN c.adm_wt_kg / (c.height_cm / 100.0) ^ 2 END AS bmi,
       -- 外科入院：有记录的手术部位，或有手术记录（心脏手术数据 / 入 ICU 前手术时间）
       ((rs.referencevalue IS NOT NULL AND rs.referencevalue NOT IN ('Unknown', '.')) OR c.surgery_record) AS surgical
FROM fluidf.lm_cohort c
JOIN fluidf.lm_io io USING (caseid)
LEFT JOIN vent v USING (caseid)
LEFT JOIN meds m USING (caseid)
LEFT JOIN labs lb USING (caseid)
LEFT JOIN sicdb.d_references rs ON rs.referenceglobalid = c.surgicalsite;

SELECT COUNT(*) AS n, ROUND(100.0 * AVG(death_28d::int), 1) AS mort28,
       ROUND(100.0 * AVG((no_input72 OR no_output72)::int), 1) AS pct_incomplete_io,
       ROUND(AVG(net6_ml)) AS net6, ROUND(AVG(net12_ml)) AS net12, ROUND(AVG(net72_ml)) AS net72,
       ROUND(AVG(in72_ml)) AS in72, ROUND(AVG(out72_ml)) AS out72,
       ROUND(100.0 * AVG(vent72::int), 1) AS vent, ROUND(100.0 * AVG(vaso72::int), 1) AS vaso,
       ROUND(100.0 * AVG(surgical::int), 1) AS surg, ROUND(100.0 * AVG((saps3 IS NULL)::int), 1) AS saps_miss,
       ROUND(100.0 * AVG((lactate_max IS NULL)::int), 1) AS lac_miss
FROM fluidf.lm_cov;
