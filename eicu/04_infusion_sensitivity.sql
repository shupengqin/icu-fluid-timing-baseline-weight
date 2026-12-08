-- =====================================================================
-- eICU 敏感性分析：把 infusiondrug 记录的泵入体积加入入量，检验区间偏倚（+0.19 kg）是否来自漏记的泵入药物
--   体积：infusionrate（mL/h，数值）× 持续时间；持续到同一药物下一条记录为止，最长 120 分钟
--   归属：按每段起点 offset 归入配对窗口 (t1, t2]
--   医院分类：在用过泵入药物的患者中，I/O 流程表里出现泵入药物体积条目的比例
--   依赖：eicu/01_build.sql
-- =====================================================================

DROP TABLE IF EXISTS fluidf.inf_seg;
CREATE TABLE fluidf.inf_seg AS
WITH r AS (
  SELECT i.patientunitstayid, i.drugname, i.infusionoffset AS off, i.infusionrate::numeric AS rate_mlh,
         LEAD(i.infusionoffset) OVER (PARTITION BY i.patientunitstayid, i.drugname ORDER BY i.infusionoffset) AS next_off
  FROM public.infusiondrug i JOIN fluidf.cohort USING (patientunitstayid)
  WHERE i.infusionrate ~ '^[0-9]+(\.[0-9]+)?$' AND i.infusionrate::numeric BETWEEN 0 AND 1000
)
SELECT patientunitstayid, off,
       rate_mlh * (LEAST(COALESCE(next_off, off + 120), off + 120) - off) / 60.0 AS vol_ml
FROM r
WHERE rate_mlh > 0;
CREATE INDEX ON fluidf.inf_seg (patientunitstayid, off);

DROP TABLE IF EXISTS fluidf.win_inf;
CREATE TABLE fluidf.win_inf AS
SELECT w.wtype, w.wid, SUM(s.vol_ml) AS inf_ml
FROM fluidf.windows w
JOIN fluidf.inf_seg s ON s.patientunitstayid = w.patientunitstayid AND s.off > w.t_start AND s.off <= w.t_end
WHERE w.wtype = 'pair'
GROUP BY 1, 2;

DROP TABLE IF EXISTS fluidf.hosp_infcapture;
CREATE TABLE fluidf.hosp_infcapture AS
WITH inf_pts AS (SELECT DISTINCT patientunitstayid FROM fluidf.inf_seg),
io_drug AS (
  SELECT DISTINCT io.patientunitstayid
  FROM public.intakeoutput io JOIN inf_pts USING (patientunitstayid)
  WHERE io.cellpath ILIKE '%|Intake (ml)|%'
    AND io.celllabel ~* '(volume \(ml\)|norepi|levophed|propofol|heparin|insulin|vasopressin|fentanyl|midazolam|dexmed|precedex|nicardipine|diltiazem|amiodarone|esmolol|phenylephrine|dopamine|dobutamine|epinephrine|infusion|drip)'
)
SELECT c.hospitalid, COUNT(*) AS n_inf_pts, AVG((d.patientunitstayid IS NOT NULL)::int) AS frac_io_has_drug_volume
FROM inf_pts p JOIN fluidf.cohort c USING (patientunitstayid)
LEFT JOIN io_drug d USING (patientunitstayid)
GROUP BY 1;

SELECT hospitalid, n_inf_pts, ROUND(100 * frac_io_has_drug_volume, 1) AS pct_io_has_drug_volume
FROM fluidf.hosp_infcapture ORDER BY frac_io_has_drug_volume;
SELECT COUNT(*) AS n_pair_windows_with_infusion, ROUND(AVG(inf_ml)) AS mean_inf_ml,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY inf_ml)) AS median_inf_ml
FROM fluidf.win_inf;
