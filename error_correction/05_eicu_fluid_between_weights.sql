-- =====================================================================
-- eICU：入科体重（admissionweight，视为入科时 offset 0 记录）与第 0 天首次实测体重 W0 之间的净出入量
--   窗口 (0, W0 offset]，与 lm72 窗口 (0, 4320] 同一口径（nettotal，每个记录时刻一次）
--   早期 = (0, W0]，后期 = (W0, 4320]，两者相加 = lm72
-- =====================================================================
DROP TABLE IF EXISTS fluidf.aw_w0_io;
CREATE TABLE fluidf.aw_w0_io AS
SELECT w.patientunitstayid, w.off AS w0_off, w.off / 60.0 AS gap_h,
       COALESCE(SUM(o.net_ml), 0) AS net_ml,
       NOT COALESCE(BOOL_OR(o.has_in), false)  AS no_input,
       NOT COALESCE(BOOL_OR(o.has_out), false) AS no_output
FROM fluidf.wt_events w
LEFT JOIN fluidf.io_offsets o
  ON o.patientunitstayid = w.patientunitstayid AND o.off > 0 AND o.off <= w.off
WHERE w.icu_day = 0
GROUP BY 1, 2, 3;
CREATE INDEX ON fluidf.aw_w0_io (patientunitstayid);

SELECT COUNT(*) AS n, ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS med_gap_h,
       ROUND(AVG(net_ml)) AS mean_net_ml FROM fluidf.aw_w0_io;
