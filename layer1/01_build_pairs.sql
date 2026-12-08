-- =====================================================================
-- 方向F 第一层：MIMIC-IV 区间配对与区间内出入量
-- 输出：fluidf.cohort / fluidf.wt_events / fluidf.pairs / fluidf.pair_io / fluidf.cum_io
-- 口径：
--   队列   每人首次 ICU，ICU LOS ≥ 48h，年龄 ≥ 18
--   体重   224639 每日体重，30–250 kg，每个 ICU 日取当天第一条（去除重复录入）
--   配对   相邻两次称重事件 (t1, t2]，此处保留 ≤ 48h 的全部配对，分析时再按 12–36h 筛选
--   入量   ingredientevents 中 "Water"（每条输入的总体积，含药物载液、血制品、营养），按时间重叠比例分摊
--   出量   outputevents 全部条目（mL）；GU Irrigant Volume In(227488) 记为负；TF Residual(227510) 不计
--   CRRT   净脱水 226457，同一小时缺失时用 224191 补（两者为同一量，不相加）
-- =====================================================================

CREATE SCHEMA IF NOT EXISTS fluidf;

-- ---------- 队列 ----------
DROP TABLE IF EXISTS fluidf.cohort;
CREATE TABLE fluidf.cohort AS
SELECT i.subject_id, i.hadm_id, i.stay_id, i.intime, i.outtime, i.first_careunit,
       EXTRACT(EPOCH FROM (i.outtime - i.intime)) / 3600.0 AS los_h,
       a.age
FROM (
  SELECT *, ROW_NUMBER() OVER (PARTITION BY subject_id ORDER BY intime) AS rn
  FROM mimiciv_icu.icustays
) i
JOIN mimiciv_derived.age a ON a.hadm_id = i.hadm_id
WHERE i.rn = 1
  AND i.outtime - i.intime >= INTERVAL '48 hours'
  AND a.age >= 18;
CREATE INDEX ON fluidf.cohort (stay_id);

-- ---------- 体重事件 ----------
DROP TABLE IF EXISTS fluidf.wt_events;
CREATE TABLE fluidf.wt_events AS
SELECT DISTINCT ON (c.stay_id, FLOOR(EXTRACT(EPOCH FROM (ce.charttime - c.intime)) / 86400))
       c.stay_id, ce.charttime, ce.valuenum AS wt_kg,
       FLOOR(EXTRACT(EPOCH FROM (ce.charttime - c.intime)) / 86400)::int AS icu_day
FROM fluidf.cohort c
JOIN mimiciv_icu.chartevents ce ON ce.stay_id = c.stay_id
WHERE ce.itemid = 224639
  AND ce.valuenum BETWEEN 30 AND 250
  AND ce.charttime BETWEEN c.intime AND c.outtime
ORDER BY c.stay_id, FLOOR(EXTRACT(EPOCH FROM (ce.charttime - c.intime)) / 86400), ce.charttime;
CREATE INDEX ON fluidf.wt_events (stay_id, charttime);

-- 入科体重（226512 kg / 226531 lb），取最早一条
DROP TABLE IF EXISTS fluidf.adm_wt;
CREATE TABLE fluidf.adm_wt AS
SELECT DISTINCT ON (c.stay_id) c.stay_id, ce.charttime,
       CASE WHEN ce.itemid = 226531 THEN ce.valuenum * 0.453592 ELSE ce.valuenum END AS adm_wt_kg
FROM fluidf.cohort c
JOIN mimiciv_icu.chartevents ce ON ce.stay_id = c.stay_id
WHERE ce.itemid IN (226512, 226531)
  AND (CASE WHEN ce.itemid = 226531 THEN ce.valuenum * 0.453592 ELSE ce.valuenum END) BETWEEN 30 AND 250
  AND ce.charttime <= c.intime + INTERVAL '24 hours'
ORDER BY c.stay_id, ce.charttime;

-- ---------- 配对 ----------
DROP TABLE IF EXISTS fluidf.pairs;
CREATE TABLE fluidf.pairs AS
SELECT ROW_NUMBER() OVER (ORDER BY stay_id, t2) AS pair_id, x.*,
       EXTRACT(EPOCH FROM (t2 - t1)) / 3600.0 AS gap_h
FROM (
  SELECT stay_id,
         LAG(charttime) OVER w AS t1, charttime AS t2,
         LAG(wt_kg)     OVER w AS wt1, wt_kg     AS wt2,
         LAG(icu_day)   OVER w AS day1, icu_day  AS day2
  FROM fluidf.wt_events
  WINDOW w AS (PARTITION BY stay_id ORDER BY charttime)
) x
WHERE t1 IS NOT NULL
  AND t2 - t1 <= INTERVAL '48 hours';
CREATE INDEX ON fluidf.pairs (stay_id);

-- ---------- 通用：任意时间窗 (t_start, t_end] 的出入量 ----------
-- 用一张"窗口表"同时服务于区间配对和累积分析
DROP TABLE IF EXISTS fluidf.windows;
CREATE TABLE fluidf.windows AS
SELECT 'pair'::text AS wtype, pair_id AS wid, stay_id, t1 AS t_start, t2 AS t_end
FROM fluidf.pairs
UNION ALL
-- 累积：入科时刻 → 第 3 天 / 第 7 天的称重时刻（icu_day 2 = 48–72h，icu_day 6 = 144–168h）
SELECT 'cum_d' || (w.icu_day + 1), w.stay_id::bigint, w.stay_id, c.intime, w.charttime
FROM fluidf.wt_events w
JOIN fluidf.cohort c USING (stay_id)
WHERE w.icu_day IN (2, 6);
CREATE INDEX ON fluidf.windows (stay_id);

-- 入量：Water ingredient，按 [starttime, endtime] 与窗口的重叠比例分摊
DROP TABLE IF EXISTS fluidf.win_in;
CREATE TABLE fluidf.win_in AS
WITH water AS (
  SELECT itemid FROM mimiciv_icu.d_items WHERE label = 'Water' AND linksto = 'ingredientevents'
)
SELECT w.wtype, w.wid,
       SUM(CASE
             WHEN g.endtime <= g.starttime
               THEN CASE WHEN g.starttime > w.t_start AND g.starttime <= w.t_end THEN g.amount ELSE 0 END
             ELSE g.amount
                  * GREATEST(0, EXTRACT(EPOCH FROM (LEAST(g.endtime, w.t_end) - GREATEST(g.starttime, w.t_start))))
                  / EXTRACT(EPOCH FROM (g.endtime - g.starttime))
           END) AS in_ml
FROM fluidf.windows w
JOIN mimiciv_icu.ingredientevents g
  ON g.stay_id = w.stay_id
 AND g.starttime < w.t_end
 AND g.endtime   > w.t_start - INTERVAL '1 second'
WHERE g.itemid IN (SELECT itemid FROM water)
  AND g.amountuom ILIKE 'ml'
GROUP BY 1, 2;

-- 输血量（用于敏感性分析：排除区间内输血者）
DROP TABLE IF EXISTS fluidf.win_blood;
CREATE TABLE fluidf.win_blood AS
SELECT w.wtype, w.wid, SUM(ie.amount) AS blood_ml
FROM fluidf.windows w
JOIN mimiciv_icu.inputevents ie
  ON ie.stay_id = w.stay_id AND ie.starttime < w.t_end AND ie.endtime > w.t_start
WHERE ie.ordercategoryname = '07-Blood Products' AND ie.amountuom ILIKE 'ml'
GROUP BY 1, 2;

-- 出量：outputevents（不含 CRRT），按 charttime 归入 (t_start, t_end]
DROP TABLE IF EXISTS fluidf.win_out;
CREATE TABLE fluidf.win_out AS
SELECT w.wtype, w.wid,
       SUM(CASE WHEN oe.itemid = 227488 THEN -oe.value ELSE oe.value END) AS out_ml,
       SUM(oe.value) FILTER (WHERE oe.itemid IN (226559, 226560, 226561, 226567, 226563, 226564,
                                                 226565, 226557, 226558, 226584, 227489)) AS uo_ml
FROM fluidf.windows w
JOIN mimiciv_icu.outputevents oe
  ON oe.stay_id = w.stay_id AND oe.charttime > w.t_start AND oe.charttime <= w.t_end
WHERE oe.itemid <> 227510
  AND oe.value IS NOT NULL
GROUP BY 1, 2;

-- CRRT 净脱水：每小时取 226457，缺失时用 224191
DROP TABLE IF EXISTS fluidf.crrt_hourly;
CREATE TABLE fluidf.crrt_hourly AS
SELECT stay_id, date_trunc('hour', charttime) AS h,
       COALESCE(SUM(valuenum) FILTER (WHERE itemid = 226457),
                SUM(valuenum) FILTER (WHERE itemid = 224191)) AS uf_ml,
       MAX(charttime) AS charttime
FROM mimiciv_icu.chartevents
WHERE itemid IN (226457, 224191)
  AND valuenum IS NOT NULL
  AND stay_id IN (SELECT stay_id FROM fluidf.cohort)
GROUP BY 1, 2;
CREATE INDEX ON fluidf.crrt_hourly (stay_id, charttime);

DROP TABLE IF EXISTS fluidf.win_crrt;
CREATE TABLE fluidf.win_crrt AS
SELECT w.wtype, w.wid, SUM(ch.uf_ml) AS crrt_uf_ml
FROM fluidf.windows w
JOIN fluidf.crrt_hourly ch
  ON ch.stay_id = w.stay_id AND ch.charttime > w.t_start AND ch.charttime <= w.t_end
GROUP BY 1, 2;

-- CRRT 是否进行中（模式记录或超滤记录）
DROP TABLE IF EXISTS fluidf.win_crrt_on;
CREATE TABLE fluidf.win_crrt_on AS
SELECT DISTINCT w.wtype, w.wid
FROM fluidf.windows w
JOIN mimiciv_icu.chartevents ce
  ON ce.stay_id = w.stay_id AND ce.charttime > w.t_start AND ce.charttime <= w.t_end
WHERE ce.itemid IN (227290, 226457, 224191);

-- ---------- 汇总 ----------
DROP TABLE IF EXISTS fluidf.win_io;
CREATE TABLE fluidf.win_io AS
SELECT w.wtype, w.wid, w.stay_id, w.t_start, w.t_end,
       COALESCE(i.in_ml, 0)         AS in_ml,
       COALESCE(o.out_ml, 0)        AS out_ml,
       COALESCE(o.uo_ml, 0)         AS uo_ml,
       COALESCE(cr.crrt_uf_ml, 0)   AS crrt_uf_ml,
       COALESCE(b.blood_ml, 0)      AS blood_ml,
       (con.wid IS NOT NULL)        AS crrt_on,
       (i.wid IS NULL)              AS no_input_rows,
       (o.wid IS NULL)              AS no_output_rows,
       COALESCE(i.in_ml, 0) - COALESCE(o.out_ml, 0) - COALESCE(cr.crrt_uf_ml, 0) AS net_ml
FROM fluidf.windows w
LEFT JOIN fluidf.win_in      i   USING (wtype, wid)
LEFT JOIN fluidf.win_out     o   USING (wtype, wid)
LEFT JOIN fluidf.win_crrt    cr  USING (wtype, wid)
LEFT JOIN fluidf.win_blood   b   USING (wtype, wid)
LEFT JOIN fluidf.win_crrt_on con USING (wtype, wid);

SELECT wtype, COUNT(*) AS n, ROUND(AVG(in_ml)) AS mean_in, ROUND(AVG(out_ml)) AS mean_out,
       ROUND(AVG(crrt_uf_ml)) AS mean_crrt, ROUND(AVG(net_ml)) AS mean_net,
       ROUND(100.0 * AVG(no_input_rows::int), 1) AS pct_no_input, ROUND(100.0 * AVG(crrt_on::int), 1) AS pct_crrt
FROM fluidf.win_io GROUP BY 1;
