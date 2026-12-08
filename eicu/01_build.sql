-- =====================================================================
-- 方向F eICU 复制：第一层与第三层的数据表（eicu 库，fluidf 模式）
-- 口径（与 MIMIC 对齐）：
--   队列   每人首个 ICU 住院，ICU LOS ≥ 48h，年龄 ≥ 18，位于出入量完整医院
--          （≥50 名 LOS≥48h 患者，入量日覆盖与尿量日覆盖均 ≥ 0.8）
--   体重   intakeoutput "Bodyweight (kg)/(lb)"，30–250 kg；同一时刻 kg/lb 两行按体重值固定取一行；
--          每个 ICU 日取当天第一条
--   入科体重  patient.admissionweight
--   出入量  每个记录时刻取一次 nettotal（= intaketotal − outputtotal + dialysistotal，
--          dialysistotal 为负表示净脱水），按 offset 归入 (t_start, t_end]
--   结局   入科后 28 天内院内死亡（eICU 无出院后随访）
-- 所有 offset 单位为分钟
-- =====================================================================

CREATE SCHEMA IF NOT EXISTS fluidf;

-- ---------- 队列与完整医院 ----------
DROP TABLE IF EXISTS fluidf.cohort_all;
CREATE TABLE fluidf.cohort_all AS
SELECT patientunitstayid, uniquepid, hospitalid, unittype, unitdischargeoffset,
       unitdischargeoffset / 60.0 AS los_h,
       CASE WHEN age = '> 89' THEN 90 WHEN age ~ '^[0-9]+$' THEN age::int END AS age,
       gender, admissionweight, admissionheight, unitadmitsource, apacheadmissiondx,
       hospitaldischargeoffset, hospitaldischargestatus
FROM (SELECT p.*, ROW_NUMBER() OVER (PARTITION BY uniquepid
             ORDER BY hospitaldischargeyear, patienthealthsystemstayid, unitvisitnumber) AS rn
      FROM public.patient p) s
WHERE rn = 1 AND unitdischargeoffset >= 2880;

DROP TABLE IF EXISTS fluidf.hosp;
CREATE TABLE fluidf.hosp AS
WITH days AS (
  SELECT c.patientunitstayid, c.hospitalid, gs.d AS icu_day
  FROM fluidf.cohort_all c CROSS JOIN LATERAL generate_series(0, FLOOR(c.unitdischargeoffset / 1440.0)::int - 1) gs(d)
),
io AS (
  SELECT io.patientunitstayid, FLOOR(io.intakeoutputoffset / 1440.0)::int AS icu_day,
         BOOL_OR(io.cellpath ILIKE '%|Intake (ml)|%') AS has_in,
         BOOL_OR(io.cellpath ILIKE '%|Output (ml)|%' AND (io.cellpath || ' ' || io.celllabel) ~* '(urin|foley|void)') AS has_uo
  FROM public.intakeoutput io JOIN fluidf.cohort_all USING (patientunitstayid)
  WHERE io.intakeoutputoffset >= 0 GROUP BY 1, 2
)
SELECT d.hospitalid, COUNT(DISTINCT d.patientunitstayid) AS n_stays,
       AVG(COALESCE(io.has_in, false)::int) AS f_in, AVG(COALESCE(io.has_uo, false)::int) AS f_uo
FROM days d LEFT JOIN io USING (patientunitstayid, icu_day)
GROUP BY 1;

DROP TABLE IF EXISTS fluidf.cohort;
CREATE TABLE fluidf.cohort AS
SELECT c.*
FROM fluidf.cohort_all c
JOIN fluidf.hosp h USING (hospitalid)
WHERE h.n_stays >= 50 AND h.f_in >= 0.8 AND h.f_uo >= 0.8
  AND c.age >= 18;
CREATE INDEX ON fluidf.cohort (patientunitstayid);

-- ---------- 出入量：每个记录时刻一行 ----------
DROP TABLE IF EXISTS fluidf.io_offsets;
CREATE TABLE fluidf.io_offsets AS
SELECT io.patientunitstayid, io.intakeoutputoffset AS off,
       MAX(io.intaketotal) AS in_ml, MAX(io.outputtotal) AS out_ml,
       MAX(io.dialysistotal) AS dial_ml, MAX(io.nettotal) AS net_ml,
       BOOL_OR(io.cellpath ILIKE '%|Intake (ml)|%') AS has_in,
       BOOL_OR(io.cellpath ILIKE '%|Output (ml)|%') AS has_out,
       BOOL_OR(io.cellpath ILIKE '%|Blood Products (ml)|%' AND io.cellvaluenumeric > 0) AS has_blood
FROM public.intakeoutput io
JOIN fluidf.cohort c USING (patientunitstayid)
GROUP BY 1, 2;
CREATE INDEX ON fluidf.io_offsets (patientunitstayid, off);

-- ---------- 体重事件 ----------
DROP TABLE IF EXISTS fluidf.wt_raw;
CREATE TABLE fluidf.wt_raw AS
SELECT DISTINCT ON (patientunitstayid, off) *
FROM (
  SELECT io.patientunitstayid, io.intakeoutputoffset AS off,
         CASE WHEN io.cellpath ILIKE '%(lb)%' THEN io.cellvaluenumeric * 0.453592 ELSE io.cellvaluenumeric END AS wt_kg
  FROM public.intakeoutput io JOIN fluidf.cohort c USING (patientunitstayid)
  WHERE io.cellpath ILIKE '%Bodyweight%' AND io.cellvaluenumeric IS NOT NULL
    AND io.intakeoutputoffset BETWEEN 0 AND c.unitdischargeoffset
) x
WHERE wt_kg BETWEEN 30 AND 250
ORDER BY patientunitstayid, off, wt_kg;

DROP TABLE IF EXISTS fluidf.wt_events;
CREATE TABLE fluidf.wt_events AS
SELECT DISTINCT ON (patientunitstayid, FLOOR(off / 1440.0))
       patientunitstayid, off, wt_kg, FLOOR(off / 1440.0)::int AS icu_day
FROM fluidf.wt_raw
ORDER BY patientunitstayid, FLOOR(off / 1440.0), off;
CREATE INDEX ON fluidf.wt_events (patientunitstayid, off);

-- ---------- 配对 ----------
DROP TABLE IF EXISTS fluidf.pairs;
CREATE TABLE fluidf.pairs AS
SELECT ROW_NUMBER() OVER (ORDER BY patientunitstayid, t2) AS pair_id, x.*, (t2 - t1) / 60.0 AS gap_h
FROM (
  SELECT patientunitstayid,
         LAG(off) OVER w AS t1, off AS t2, LAG(wt_kg) OVER w AS wt1, wt_kg AS wt2
  FROM fluidf.wt_events
  WINDOW w AS (PARTITION BY patientunitstayid ORDER BY off)
) x
WHERE t1 IS NOT NULL AND t2 - t1 <= 2880;

-- ---------- 窗口 ----------
DROP TABLE IF EXISTS fluidf.windows;
CREATE TABLE fluidf.windows AS
SELECT 'pair'::text AS wtype, pair_id AS wid, patientunitstayid, t1 AS t_start, t2 AS t_end FROM fluidf.pairs
UNION ALL
-- 累积：入科 → 第 3 / 7 天称重时刻
SELECT 'cum_d' || (icu_day + 1), patientunitstayid, patientunitstayid, 0, off
FROM fluidf.wt_events WHERE icu_day IN (2, 6)
UNION ALL
-- 累积：第 0 天首次称重 → 第 3 天称重
SELECT 'cum0_d3', w0.patientunitstayid, w0.patientunitstayid, w0.off, w3.off
FROM fluidf.wt_events w0 JOIN fluidf.wt_events w3 ON w3.patientunitstayid = w0.patientunitstayid AND w3.icu_day = 2
WHERE w0.icu_day = 0
UNION ALL
-- landmark：0–72h
SELECT 'lm72', patientunitstayid, patientunitstayid, 0, 4320
FROM fluidf.cohort WHERE unitdischargeoffset >= 4320;
CREATE INDEX ON fluidf.windows (patientunitstayid);

-- 透析/CRRT 进行中（治疗记录）
DROP TABLE IF EXISTS fluidf.crrt_tx;
CREATE TABLE fluidf.crrt_tx AS
SELECT t.patientunitstayid, t.treatmentoffset AS off
FROM public.treatment t JOIN fluidf.cohort USING (patientunitstayid)
WHERE t.treatmentstring ~* '(c v v h|cvvh|crrt|scuf|ultrafiltration|c a v h|sled|hemodialysis)';

DROP TABLE IF EXISTS fluidf.win_io;
CREATE TABLE fluidf.win_io AS
SELECT w.wtype, w.wid, w.patientunitstayid, w.t_start, w.t_end,
       COALESCE(SUM(o.in_ml), 0)   AS in_ml,
       COALESCE(SUM(o.out_ml), 0)  AS out_ml,
       COALESCE(SUM(o.dial_ml), 0) AS dial_ml,
       COALESCE(SUM(o.net_ml), 0)  AS net_ml,
       NOT COALESCE(BOOL_OR(o.has_in), false)  AS no_input_rows,
       NOT COALESCE(BOOL_OR(o.has_out), false) AS no_output_rows,
       COALESCE(BOOL_OR(o.has_blood), false)   AS transfused,
       COALESCE(BOOL_OR(o.dial_ml <> 0), false) AS crrt_on
FROM fluidf.windows w
LEFT JOIN fluidf.io_offsets o
  ON o.patientunitstayid = w.patientunitstayid AND o.off > w.t_start AND o.off <= w.t_end
GROUP BY 1, 2, 3, 4, 5;

-- ---------- 窗口层面协变量：体温、袢利尿剂、机械通气、透析治疗记录 ----------
DROP TABLE IF EXISTS fluidf.temp;
CREATE TABLE fluidf.temp AS
SELECT n.patientunitstayid, n.nursingchartoffset AS off,
       CASE WHEN n.nursingchartcelltypevalname = 'Temperature (F)'
            THEN (n.nursingchartvalue::numeric - 32) / 1.8 ELSE n.nursingchartvalue::numeric END AS temp_c
FROM public.nursecharting n JOIN fluidf.cohort USING (patientunitstayid)
WHERE n.nursingchartcelltypevalname IN ('Temperature (C)', 'Temperature (F)')
  AND n.nursingchartvalue ~ '^[0-9]+(\.[0-9]+)?$';
CREATE INDEX ON fluidf.temp (patientunitstayid, off);

DROP TABLE IF EXISTS fluidf.loop_tx;
CREATE TABLE fluidf.loop_tx AS
SELECT m.patientunitstayid, m.drugstartoffset AS off_start, GREATEST(m.drugstopoffset, m.drugstartoffset) AS off_end
FROM public.medication m JOIN fluidf.cohort USING (patientunitstayid)
WHERE m.drugname ~* '(furosemide|lasix|bumetanide|bumex|torsemide)' AND COALESCE(m.drugordercancelled, 'No') <> 'Yes'
UNION ALL
SELECT i.patientunitstayid, i.infusionoffset, i.infusionoffset
FROM public.infusiondrug i JOIN fluidf.cohort USING (patientunitstayid)
WHERE i.drugname ~* '(furosemide|lasix|bumetanide)';

DROP TABLE IF EXISTS fluidf.vent_tx;
CREATE TABLE fluidf.vent_tx AS
SELECT t.patientunitstayid, t.treatmentoffset AS off
FROM public.treatment t JOIN fluidf.cohort USING (patientunitstayid)
WHERE t.treatmentstring ILIKE 'pulmonary|ventilation and oxygenation|mechanical ventilation%';

CREATE INDEX ON fluidf.loop_tx (patientunitstayid);
CREATE INDEX ON fluidf.vent_tx (patientunitstayid, off);
CREATE INDEX ON fluidf.crrt_tx (patientunitstayid, off);

DROP TABLE IF EXISTS fluidf.win_cov;
CREATE TABLE fluidf.win_cov AS
SELECT w.wtype, w.wid,
       (SELECT MAX(t.temp_c) FROM fluidf.temp t
         WHERE t.patientunitstayid = w.patientunitstayid AND t.off > w.t_start AND t.off <= w.t_end
           AND t.temp_c BETWEEN 30 AND 45) AS tmax_c,
       EXISTS (SELECT 1 FROM fluidf.loop_tx l WHERE l.patientunitstayid = w.patientunitstayid
                 AND l.off_start <= w.t_end AND l.off_end >= w.t_start) AS loop_diuretic,
       EXISTS (SELECT 1 FROM fluidf.vent_tx v WHERE v.patientunitstayid = w.patientunitstayid
                 AND v.off > w.t_start - 1440 AND v.off <= w.t_end) AS invasive_vent,
       EXISTS (SELECT 1 FROM fluidf.crrt_tx r WHERE r.patientunitstayid = w.patientunitstayid
                 AND r.off > w.t_start - 1440 AND r.off <= w.t_end) AS dialysis_tx
FROM fluidf.windows w;

SELECT wtype, COUNT(*) AS n, ROUND(AVG(net_ml)) AS mean_net, ROUND(100.0 * AVG(no_input_rows::int), 1) AS pct_no_in,
       ROUND(100.0 * AVG(crrt_on::int), 1) AS pct_dial_fluid
FROM fluidf.win_io GROUP BY 1;
SELECT COUNT(*) AS n_cohort, COUNT(DISTINCT hospitalid) AS n_hosp FROM fluidf.cohort;
