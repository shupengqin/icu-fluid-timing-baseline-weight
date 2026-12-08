-- eICU 复制前的结构核对（只查询，不建持久表）

-- 完整医院（与 02c 同口径：≥50 名 LOS≥48h 患者，入量日覆盖与尿量日覆盖均 ≥0.8）
DROP TABLE IF EXISTS tmp_cohort;
CREATE TEMP TABLE tmp_cohort AS
SELECT patientunitstayid, hospitalid, unitdischargeoffset
FROM (SELECT p.*, ROW_NUMBER() OVER (PARTITION BY uniquepid
             ORDER BY hospitaldischargeyear, patienthealthsystemstayid, unitvisitnumber) AS rn
      FROM public.patient p) s
WHERE rn = 1 AND unitdischargeoffset >= 2880;

DROP TABLE IF EXISTS tmp_hosp;
CREATE TEMP TABLE tmp_hosp AS
WITH days AS (
  SELECT c.patientunitstayid, c.hospitalid, gs.d AS icu_day
  FROM tmp_cohort c CROSS JOIN LATERAL generate_series(0, FLOOR(c.unitdischargeoffset / 1440.0)::int - 1) gs(d)
),
io AS (
  SELECT io.patientunitstayid, FLOOR(io.intakeoutputoffset / 1440.0)::int AS icu_day,
         BOOL_OR(io.cellpath ILIKE '%|Intake (ml)|%') AS has_in,
         BOOL_OR(io.cellpath ILIKE '%|Output (ml)|%' AND (io.cellpath || ' ' || io.celllabel) ~* '(urin|foley|void)') AS has_uo
  FROM public.intakeoutput io JOIN tmp_cohort USING (patientunitstayid)
  WHERE io.intakeoutputoffset >= 0 GROUP BY 1, 2
)
SELECT d.hospitalid, COUNT(DISTINCT d.patientunitstayid) AS n_stays,
       AVG(COALESCE(io.has_in, false)::int) AS f_in, AVG(COALESCE(io.has_uo, false)::int) AS f_uo
FROM days d LEFT JOIN io USING (patientunitstayid, icu_day)
GROUP BY 1;

-- E1. intaketotal/outputtotal/dialysistotal/nettotal 的含义：同一 offset 是否重复、nettotal 是否等于 in − out + dialysis
WITH x AS (
  SELECT io.patientunitstayid, io.intakeoutputoffset,
         COUNT(*) AS n_rows,
         COUNT(DISTINCT (io.intaketotal, io.outputtotal, io.dialysistotal, io.nettotal)) AS n_distinct_totals,
         MAX(io.intaketotal) AS intot, MAX(io.outputtotal) AS outtot, MAX(io.dialysistotal) AS dtot, MAX(io.nettotal) AS nettot,
         SUM(io.cellvaluenumeric) FILTER (WHERE io.cellpath ILIKE '%|Intake (ml)|%') AS sum_in_cells,
         SUM(io.cellvaluenumeric) FILTER (WHERE io.cellpath ILIKE '%|Output (ml)|%') AS sum_out_cells,
         SUM(io.cellvaluenumeric) FILTER (WHERE io.cellpath ILIKE '%|Dialysis (ml)|%') AS sum_dial_cells
  FROM public.intakeoutput io
  JOIN tmp_cohort c USING (patientunitstayid)
  JOIN tmp_hosp h USING (hospitalid)
  WHERE h.n_stays >= 50 AND h.f_in >= 0.8 AND h.f_uo >= 0.8
  GROUP BY 1, 2
)
SELECT COUNT(*) AS n_offsets,
       ROUND(100.0 * AVG((n_distinct_totals = 1)::int), 1) AS pct_totals_constant_within_offset,
       ROUND(100.0 * AVG((ABS(nettot - (intot - outtot + dtot)) < 0.5)::int), 1) AS pct_net_eq_in_minus_out_plus_dial,
       ROUND(100.0 * AVG((ABS(nettot - (intot - outtot - dtot)) < 0.5)::int), 1) AS pct_net_eq_in_minus_out_minus_dial,
       ROUND(100.0 * AVG((ABS(intot - COALESCE(sum_in_cells, 0)) < 0.5)::int), 1) AS pct_intake_eq_cell_sum,
       ROUND(100.0 * AVG((ABS(outtot - COALESCE(sum_out_cells, 0)) < 0.5)::int), 1) AS pct_output_eq_cell_sum,
       ROUND(100.0 * AVG((ABS(dtot - COALESCE(sum_dial_cells, 0)) < 0.5)::int)
             FILTER (WHERE dtot <> 0), 1) AS pct_dial_eq_cell_sum
FROM x;

-- E2. 完整医院中，Dialysis (ml) In/Out 的符号与 dialysistotal
SELECT io.celllabel, COUNT(*) AS n,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY io.cellvaluenumeric)::numeric, 0) AS med_cell,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY io.dialysistotal)::numeric, 0) AS med_dialysistotal
FROM public.intakeoutput io
JOIN tmp_cohort c USING (patientunitstayid) JOIN tmp_hosp h USING (hospitalid)
WHERE h.n_stays >= 50 AND h.f_in >= 0.8 AND h.f_uo >= 0.8
  AND io.cellpath ILIKE '%|Dialysis (ml)|%'
GROUP BY 1;

-- E3. 完整医院中，泵入药物是否进入 intakeoutput（"Infusions" 类条目）
SELECT split_part(io.cellpath, '|', 5) AS intake_group, COUNT(*) AS n_rows, COUNT(DISTINCT io.patientunitstayid) AS n_stays
FROM public.intakeoutput io
JOIN tmp_cohort c USING (patientunitstayid) JOIN tmp_hosp h USING (hospitalid)
WHERE h.n_stays >= 50 AND h.f_in >= 0.8 AND h.f_uo >= 0.8
  AND io.cellpath ILIKE '%|Intake (ml)|%'
GROUP BY 1 ORDER BY 2 DESC LIMIT 15;

-- E4. 入科体重 vs 第 0 天首次护理称重（完整医院 + 全部医院）
WITH w AS (
  SELECT DISTINCT ON (io.patientunitstayid) io.patientunitstayid, io.intakeoutputoffset AS off,
         CASE WHEN io.cellpath ILIKE '%(lb)%' THEN io.cellvaluenumeric * 0.453592 ELSE io.cellvaluenumeric END AS wt0
  FROM public.intakeoutput io JOIN tmp_cohort USING (patientunitstayid)
  WHERE io.cellpath ILIKE '%Bodyweight%' AND io.intakeoutputoffset BETWEEN 0 AND 1439
    AND (CASE WHEN io.cellpath ILIKE '%(lb)%' THEN io.cellvaluenumeric * 0.453592 ELSE io.cellvaluenumeric END) BETWEEN 30 AND 250
  ORDER BY io.patientunitstayid, io.intakeoutputoffset, io.cellvaluenumeric
),
j AS (
  SELECT w.*, p.admissionweight AS aw, c.hospitalid,
         (h.n_stays >= 50 AND h.f_in >= 0.8 AND h.f_uo >= 0.8) AS complete
  FROM w JOIN public.patient p USING (patientunitstayid) JOIN tmp_cohort c USING (patientunitstayid)
  JOIN tmp_hosp h ON h.hospitalid = c.hospitalid
  WHERE p.admissionweight BETWEEN 30 AND 250
)
SELECT complete, COUNT(*) AS n, ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY off / 60.0)::numeric, 1) AS med_gap_h,
       ROUND(100.0 * AVG((ABS(wt0 - aw) < 0.05)::int), 1) AS pct_identical,
       ROUND(100.0 * AVG((ABS(wt0 - aw) > 2)::int), 1) AS pct_gt2kg,
       ROUND(100.0 * AVG((ABS(wt0 - aw) > 5)::int), 1) AS pct_gt5kg,
       ROUND(STDDEV(wt0 - aw)::numeric, 2) AS sd_diff,
       ROUND(100.0 * AVG((aw = ROUND(aw))::int), 1) AS pct_aw_integer,
       ROUND(100.0 * AVG((ABS(wt0 - ROUND(wt0)) < 0.01)::int), 1) AS pct_wt0_integer
FROM j GROUP BY ROLLUP (complete);

-- E5. 死亡时间与 APACHE 可用性
SELECT COUNT(*) AS n, ROUND(100.0 * AVG((p.hospitaldischargestatus = 'Expired')::int), 1) AS pct_hosp_death,
       ROUND(100.0 * AVG((a.apachescore > 0)::int), 1) AS pct_apache
FROM tmp_cohort c JOIN public.patient p USING (patientunitstayid)
LEFT JOIN (SELECT patientunitstayid, MAX(apachescore) AS apachescore FROM public.apachepatientresult
           WHERE apacheversion = 'IVa' GROUP BY 1) a USING (patientunitstayid);
