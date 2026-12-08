-- =====================================================================
-- 方向F 第三层：第 3 天 landmark 队列（MIMIC-IV）
--   landmark = 入科后 72h；纳入 72h 时仍在 ICU 且存活、有有效入科体重的患者
--   出入量定义：0–72h 累积净平衡 / 入科体重
--   体重定义：第 3 个 ICU 日（48–72h）首次每日体重相对入科体重的变化（只有被称重者才有）
-- 另外生成第一层累积分析的敏感性窗口：第 0 天首次实测体重 → 第 3 天体重（cum0_d3）
-- 依赖：01_build_pairs.sql、02_covariates.sql
-- =====================================================================

-- ---------- landmark 队列 ----------
DROP TABLE IF EXISTS fluidf.lm_cohort;
CREATE TABLE fluidf.lm_cohort AS
SELECT c.stay_id, c.subject_id, c.hadm_id, c.intime, c.intime + INTERVAL '72 hours' AS lm_time,
       aw.adm_wt_kg,
       COALESCE(adm.deathtime, p.dod::timestamp + INTERVAL '23 hours 59 minutes') AS death_time
FROM fluidf.cohort c
JOIN fluidf.adm_wt aw USING (stay_id)
JOIN mimiciv_hosp.patients p USING (subject_id)
JOIN mimiciv_hosp.admissions adm ON adm.hadm_id = c.hadm_id
WHERE c.los_h >= 72
  AND (COALESCE(adm.deathtime, p.dod::timestamp + INTERVAL '23 hours 59 minutes') IS NULL
       OR COALESCE(adm.deathtime, p.dod::timestamp + INTERVAL '23 hours 59 minutes') > c.intime + INTERVAL '72 hours');
CREATE INDEX ON fluidf.lm_cohort (stay_id);

-- ---------- 新窗口 ----------
DROP TABLE IF EXISTS fluidf.windows2;
CREATE TABLE fluidf.windows2 AS
SELECT 'lm72'::text AS wtype, stay_id::bigint AS wid, stay_id, intime AS t_start, lm_time AS t_end
FROM fluidf.lm_cohort
UNION ALL
SELECT 'cum0_d3', w0.stay_id::bigint, w0.stay_id, w0.charttime, w3.charttime
FROM fluidf.wt_events w0
JOIN fluidf.wt_events w3 ON w3.stay_id = w0.stay_id AND w3.icu_day = 2
WHERE w0.icu_day = 0;
CREATE INDEX ON fluidf.windows2 (stay_id);

-- 入量（Water ingredient，按重叠比例分摊）
DROP TABLE IF EXISTS fluidf.win2_in;
CREATE TABLE fluidf.win2_in AS
WITH water AS (SELECT itemid FROM mimiciv_icu.d_items WHERE label = 'Water' AND linksto = 'ingredientevents')
SELECT w.wtype, w.wid,
       SUM(CASE
             WHEN g.endtime <= g.starttime
               THEN CASE WHEN g.starttime > w.t_start AND g.starttime <= w.t_end THEN g.amount ELSE 0 END
             ELSE g.amount
                  * GREATEST(0, EXTRACT(EPOCH FROM (LEAST(g.endtime, w.t_end) - GREATEST(g.starttime, w.t_start))))
                  / EXTRACT(EPOCH FROM (g.endtime - g.starttime))
           END) AS in_ml
FROM fluidf.windows2 w
JOIN mimiciv_icu.ingredientevents g
  ON g.stay_id = w.stay_id AND g.starttime < w.t_end AND g.endtime > w.t_start - INTERVAL '1 second'
WHERE g.itemid IN (SELECT itemid FROM water) AND g.amountuom ILIKE 'ml'
GROUP BY 1, 2;

-- 出量
DROP TABLE IF EXISTS fluidf.win2_out;
CREATE TABLE fluidf.win2_out AS
SELECT w.wtype, w.wid,
       SUM(CASE WHEN oe.itemid = 227488 THEN -oe.value ELSE oe.value END) AS out_ml
FROM fluidf.windows2 w
JOIN mimiciv_icu.outputevents oe
  ON oe.stay_id = w.stay_id AND oe.charttime > w.t_start AND oe.charttime <= w.t_end
WHERE oe.itemid <> 227510 AND oe.value IS NOT NULL
GROUP BY 1, 2;

-- CRRT 净脱水（复用 fluidf.crrt_hourly）
DROP TABLE IF EXISTS fluidf.win2_crrt;
CREATE TABLE fluidf.win2_crrt AS
SELECT w.wtype, w.wid, SUM(ch.uf_ml) AS crrt_uf_ml
FROM fluidf.windows2 w
JOIN fluidf.crrt_hourly ch ON ch.stay_id = w.stay_id AND ch.charttime > w.t_start AND ch.charttime <= w.t_end
GROUP BY 1, 2;

DROP TABLE IF EXISTS fluidf.win2_io;
CREATE TABLE fluidf.win2_io AS
SELECT w.wtype, w.wid, w.stay_id, w.t_start, w.t_end,
       COALESCE(i.in_ml, 0) AS in_ml, COALESCE(o.out_ml, 0) AS out_ml, COALESCE(cr.crrt_uf_ml, 0) AS crrt_uf_ml,
       (i.wid IS NULL) AS no_input_rows, (o.wid IS NULL) AS no_output_rows,
       COALESCE(i.in_ml, 0) - COALESCE(o.out_ml, 0) - COALESCE(cr.crrt_uf_ml, 0) AS net_ml
FROM fluidf.windows2 w
LEFT JOIN fluidf.win2_in   i  USING (wtype, wid)
LEFT JOIN fluidf.win2_out  o  USING (wtype, wid)
LEFT JOIN fluidf.win2_crrt cr USING (wtype, wid);

-- ---------- landmark 协变量（只用 72h 以前的信息） ----------
DROP TABLE IF EXISTS fluidf.lm_cov;
CREATE TABLE fluidf.lm_cov AS
WITH vent AS (
  SELECT DISTINCT l.stay_id FROM fluidf.lm_cohort l
  JOIN mimiciv_derived.ventilation v ON v.stay_id = l.stay_id
  WHERE v.ventilation_status IN ('InvasiveVent', 'Tracheostomy') AND v.starttime < l.lm_time
),
vaso AS (
  SELECT DISTINCT l.stay_id FROM fluidf.lm_cohort l
  JOIN mimiciv_derived.vasoactive_agent va ON va.stay_id = l.stay_id
  WHERE va.starttime < l.lm_time
    AND COALESCE(va.norepinephrine, va.epinephrine, va.vasopressin, va.phenylephrine, va.dopamine) IS NOT NULL
),
crrt AS (
  SELECT DISTINCT l.stay_id FROM fluidf.lm_cohort l
  JOIN mimiciv_derived.crrt r ON r.stay_id = l.stay_id
  WHERE r.charttime < l.lm_time
),
loop AS (
  SELECT DISTINCT l.stay_id FROM fluidf.lm_cohort l
  JOIN mimiciv_icu.inputevents ie ON ie.stay_id = l.stay_id
  WHERE ie.itemid IN (221794, 228340, 229639) AND ie.starttime < l.lm_time
),
wt3 AS (
  SELECT w.stay_id, w.wt_kg AS wt_d3, w.charttime AS wt_d3_time
  FROM fluidf.wt_events w JOIN fluidf.lm_cohort l USING (stay_id)
  WHERE w.icu_day = 2
)
SELECT l.stay_id, l.adm_wt_kg, l.lm_time, l.death_time,
       pc.age, pc.gender, pc.first_careunit, pc.surgical, pc.bmi, pc.sofa_d1, pc.death_28d,
       ch.charlson_comorbidity_index AS charlson,
       COALESCE(s3.sepsis3, false) AS sepsis3,
       bg.lactate_max, lab.creatinine_max, lab.albumin_min,
       (vent.stay_id IS NOT NULL) AS vent72, (vaso.stay_id IS NOT NULL) AS vaso72,
       (crrt.stay_id IS NOT NULL) AS crrt72, (loop.stay_id IS NOT NULL) AS loop72,
       io.net_ml AS net72_ml, io.in_ml AS in72_ml, io.out_ml AS out72_ml, io.crrt_uf_ml AS crrt72_ml,
       io.no_input_rows AS no_input72, io.no_output_rows AS no_output72,
       wt3.wt_d3, wt3.wt_d3_time
FROM fluidf.lm_cohort l
JOIN fluidf.pt_cov pc ON pc.stay_id = l.stay_id
LEFT JOIN mimiciv_derived.charlson ch ON ch.hadm_id = pc.hadm_id
LEFT JOIN mimiciv_derived.sepsis3 s3 ON s3.stay_id = l.stay_id
LEFT JOIN mimiciv_derived.first_day_bg bg ON bg.stay_id = l.stay_id
LEFT JOIN mimiciv_derived.first_day_lab lab ON lab.stay_id = l.stay_id
LEFT JOIN vent ON vent.stay_id = l.stay_id
LEFT JOIN vaso ON vaso.stay_id = l.stay_id
LEFT JOIN crrt ON crrt.stay_id = l.stay_id
LEFT JOIN loop ON loop.stay_id = l.stay_id
LEFT JOIN fluidf.win2_io io ON io.wtype = 'lm72' AND io.wid = l.stay_id
LEFT JOIN wt3 ON wt3.stay_id = l.stay_id;

SELECT COUNT(*) AS n_landmark, COUNT(wt_d3) AS n_weighed_d3,
       ROUND(100.0 * AVG(death_28d::int), 1) AS mort28,
       ROUND(100.0 * AVG((net72_ml / (adm_wt_kg * 1000) >= 0.10)::int), 1) AS pct_io_fo10,
       ROUND(100.0 * AVG(((wt_d3 - adm_wt_kg) / adm_wt_kg >= 0.10)::int) FILTER (WHERE wt_d3 IS NOT NULL), 1) AS pct_wt_fo10,
       ROUND(100.0 * AVG((no_input72 OR no_output72)::int), 1) AS pct_incomplete_io
FROM fluidf.lm_cov;
SELECT wtype, COUNT(*) FROM fluidf.win2_io GROUP BY 1;
