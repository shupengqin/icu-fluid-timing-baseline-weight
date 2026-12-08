-- =====================================================================
-- 决定性检验：入院体重 A 与第 0 天首次实测体重 W0 之差，有多少能被两次记录之间的净液体平衡解释？
--   窗口 (A 记录时刻, W0 记录时刻]；只取 W0 晚于 A 的配对
--   净平衡口径同主分析：ingredient Water 入量（按时间重叠分摊）− outputevents（GU 冲洗记负、TF residual 不计）
--   − CRRT 净脱水（fluidf.crrt_hourly）
--   若 A ≈ W0 − 净平衡，则 A 与 W0 的差异主要是真实体重变化而非测量误差
-- =====================================================================

DROP TABLE IF EXISTS fluidf.aw_w0_windows;
CREATE TABLE fluidf.aw_w0_windows AS
SELECT a.stay_id, a.charttime AS ta, w.charttime AS t0, a.adm_wt_kg AS aw, w.wt_kg AS w0,
       EXTRACT(EPOCH FROM (w.charttime - a.charttime)) / 3600.0 AS gap_h
FROM fluidf.adm_wt a
JOIN fluidf.wt_events w ON w.stay_id = a.stay_id AND w.icu_day = 0
WHERE w.charttime > a.charttime;
CREATE INDEX ON fluidf.aw_w0_windows (stay_id);

DROP TABLE IF EXISTS fluidf.aw_w0_io;
CREATE TABLE fluidf.aw_w0_io AS
WITH water AS (SELECT itemid FROM mimiciv_icu.d_items WHERE label = 'Water' AND linksto = 'ingredientevents'),
i AS (
  SELECT w.stay_id,
         SUM(CASE WHEN g.endtime <= g.starttime
                    THEN CASE WHEN g.starttime > w.ta AND g.starttime <= w.t0 THEN g.amount ELSE 0 END
                  ELSE g.amount * GREATEST(0, EXTRACT(EPOCH FROM (LEAST(g.endtime, w.t0) - GREATEST(g.starttime, w.ta))))
                       / EXTRACT(EPOCH FROM (g.endtime - g.starttime)) END) AS in_ml
  FROM fluidf.aw_w0_windows w
  JOIN mimiciv_icu.ingredientevents g ON g.stay_id = w.stay_id AND g.starttime < w.t0 AND g.endtime > w.ta
  WHERE g.itemid IN (SELECT itemid FROM water) AND LOWER(g.amountuom) = 'ml'
  GROUP BY 1
),
o AS (
  SELECT w.stay_id, SUM(CASE WHEN oe.itemid = 227488 THEN -oe.value ELSE oe.value END) AS out_ml
  FROM fluidf.aw_w0_windows w
  JOIN mimiciv_icu.outputevents oe ON oe.stay_id = w.stay_id AND oe.charttime > w.ta AND oe.charttime <= w.t0
  WHERE oe.itemid <> 227510 AND oe.value IS NOT NULL
  GROUP BY 1
),
cr AS (
  SELECT w.stay_id, SUM(ch.uf_ml) AS crrt_ml
  FROM fluidf.aw_w0_windows w
  JOIN fluidf.crrt_hourly ch ON ch.stay_id = w.stay_id AND ch.charttime > w.ta AND ch.charttime <= w.t0
  GROUP BY 1
)
SELECT w.*, COALESCE(i.in_ml, 0) AS in_ml, COALESCE(o.out_ml, 0) AS out_ml, COALESCE(cr.crrt_ml, 0) AS crrt_ml,
       (i.stay_id IS NULL) AS no_input, (o.stay_id IS NULL) AS no_output,
       COALESCE(i.in_ml, 0) - COALESCE(o.out_ml, 0) - COALESCE(cr.crrt_ml, 0) AS net_ml
FROM fluidf.aw_w0_windows w
LEFT JOIN i USING (stay_id) LEFT JOIN o USING (stay_id) LEFT JOIN cr USING (stay_id);

SELECT COUNT(*) AS n, ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY gap_h)::numeric, 1) AS med_gap_h,
       ROUND(AVG(net_ml)) AS mean_net_ml FROM fluidf.aw_w0_io;
