-- eICU：landmark 队列入科后固定早期窗口 (0, 360] / (0, 720] 分钟的净出入量，口径同 01_build.sql 的 win_io
DROP TABLE IF EXISTS fluidf.lm_early_io;
CREATE TABLE fluidf.lm_early_io AS
SELECT 'e' || h AS wtype, l.patientunitstayid, COALESCE(SUM(o.net_ml), 0) AS net_ml
FROM fluidf.lm_cov l
CROSS JOIN (VALUES (6), (12)) v(h)
LEFT JOIN fluidf.io_offsets o ON o.patientunitstayid = l.patientunitstayid AND o.off > 0 AND o.off <= h * 60
GROUP BY 1, 2;
CREATE INDEX ON fluidf.lm_early_io (patientunitstayid);
SELECT wtype, COUNT(*), ROUND(AVG(net_ml)) FROM fluidf.lm_early_io GROUP BY 1;
