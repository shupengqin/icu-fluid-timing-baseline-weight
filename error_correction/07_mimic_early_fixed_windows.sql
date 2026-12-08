-- MIMIC-IV：landmark 队列入科后固定早期窗口 (intime, intime + 6h / 12h] 的净出入量，口径同 layer1/04_landmark.sql
DROP TABLE IF EXISTS fluidf.lm_early_win;
CREATE TABLE fluidf.lm_early_win AS
SELECT 'e' || h AS wtype, stay_id, intime AS t_start, intime + make_interval(hours => h) AS t_end
FROM fluidf.lm_cohort CROSS JOIN (VALUES (6), (12)) v(h);
CREATE INDEX ON fluidf.lm_early_win (stay_id);

DROP TABLE IF EXISTS fluidf.lm_early_io;
CREATE TABLE fluidf.lm_early_io AS
WITH water AS (SELECT itemid FROM mimiciv_icu.d_items WHERE label = 'Water' AND linksto = 'ingredientevents'),
i AS (
  SELECT w.wtype, w.stay_id,
         SUM(CASE WHEN g.endtime <= g.starttime
                    THEN CASE WHEN g.starttime > w.t_start AND g.starttime <= w.t_end THEN g.amount ELSE 0 END
                  ELSE g.amount * GREATEST(0, EXTRACT(EPOCH FROM (LEAST(g.endtime, w.t_end) - GREATEST(g.starttime, w.t_start))))
                       / EXTRACT(EPOCH FROM (g.endtime - g.starttime)) END) AS in_ml
  FROM fluidf.lm_early_win w
  JOIN mimiciv_icu.ingredientevents g
    ON g.stay_id = w.stay_id AND g.starttime < w.t_end AND g.endtime > w.t_start - INTERVAL '1 second'
  WHERE g.itemid IN (SELECT itemid FROM water) AND g.amountuom ILIKE 'ml'
  GROUP BY 1, 2
),
o AS (
  SELECT w.wtype, w.stay_id, SUM(CASE WHEN oe.itemid = 227488 THEN -oe.value ELSE oe.value END) AS out_ml
  FROM fluidf.lm_early_win w
  JOIN mimiciv_icu.outputevents oe ON oe.stay_id = w.stay_id AND oe.charttime > w.t_start AND oe.charttime <= w.t_end
  WHERE oe.itemid <> 227510 AND oe.value IS NOT NULL
  GROUP BY 1, 2
),
cr AS (
  SELECT w.wtype, w.stay_id, SUM(ch.uf_ml) AS crrt_ml
  FROM fluidf.lm_early_win w
  JOIN fluidf.crrt_hourly ch ON ch.stay_id = w.stay_id AND ch.charttime > w.t_start AND ch.charttime <= w.t_end
  GROUP BY 1, 2
)
SELECT w.wtype, w.stay_id, COALESCE(i.in_ml, 0) - COALESCE(o.out_ml, 0) - COALESCE(cr.crrt_ml, 0) AS net_ml
FROM fluidf.lm_early_win w
LEFT JOIN i USING (wtype, stay_id) LEFT JOIN o USING (wtype, stay_id) LEFT JOIN cr USING (wtype, stay_id);
CREATE INDEX ON fluidf.lm_early_io (stay_id);
SELECT wtype, COUNT(*), ROUND(AVG(net_ml)) FROM fluidf.lm_early_io GROUP BY 1;
