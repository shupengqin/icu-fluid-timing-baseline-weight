-- =====================================================================
-- MIMIC-IV：CRRT 超滤两个条目是否重复记录同一数值
--   224191 Hourly Patient Fluid Removal（mL）
--   226457 Ultrafiltrate Output（mL）
-- 另外核对：两者是否也出现在 outputevents（避免与常规出量重复计数）
-- =====================================================================

DROP TABLE IF EXISTS f0_uf;
CREATE TEMP TABLE f0_uf AS
SELECT stay_id, charttime, itemid, valuenum
FROM mimiciv_icu.chartevents
WHERE itemid IN (224191, 226457)
  AND valuenum IS NOT NULL;

-- C1. 各条目的规模与数值分布
SELECT itemid, COUNT(*) AS n_rows, COUNT(DISTINCT stay_id) AS n_stays,
       ROUND(percentile_cont(0.05) WITHIN GROUP (ORDER BY valuenum)::numeric, 1) AS p05,
       ROUND(percentile_cont(0.50) WITHIN GROUP (ORDER BY valuenum)::numeric, 1) AS p50,
       ROUND(percentile_cont(0.95) WITHIN GROUP (ORDER BY valuenum)::numeric, 1) AS p95,
       ROUND(100.0 * AVG((valuenum < 0)::int), 2) AS pct_negative,
       ROUND(100.0 * AVG((valuenum = 0)::int), 2) AS pct_zero
FROM f0_uf
GROUP BY itemid;

-- C2. 同一 stay、同一 charttime 两个条目是否同时出现、数值是否相同
WITH a AS (SELECT stay_id, charttime, AVG(valuenum) AS v FROM f0_uf WHERE itemid = 224191 GROUP BY 1, 2),
     b AS (SELECT stay_id, charttime, AVG(valuenum) AS v FROM f0_uf WHERE itemid = 226457 GROUP BY 1, 2)
SELECT COUNT(*) FILTER (WHERE a.v IS NOT NULL AND b.v IS NOT NULL) AS n_same_time_both,
       COUNT(*) FILTER (WHERE a.v IS NOT NULL AND b.v IS NULL)     AS n_only_224191,
       COUNT(*) FILTER (WHERE a.v IS NULL AND b.v IS NOT NULL)     AS n_only_226457,
       ROUND(100.0 * AVG((a.v = b.v)::int) FILTER (WHERE a.v IS NOT NULL AND b.v IS NOT NULL), 1) AS pct_equal_when_both,
       ROUND(CORR(a.v, b.v)::numeric, 3)                                                          AS corr_when_both,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY b.v - a.v)
             FILTER (WHERE a.v IS NOT NULL AND b.v IS NOT NULL)::numeric, 1)                      AS median_diff_226457_minus_224191,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY b.v / NULLIF(a.v, 0))
             FILTER (WHERE a.v > 0 AND b.v IS NOT NULL)::numeric, 2)                              AS median_ratio_226457_to_224191
FROM a FULL JOIN b USING (stay_id, charttime);

-- C3. 每个 stay 的总量比较（时间点不完全对齐时看总量）
WITH s AS (
  SELECT stay_id,
         SUM(valuenum) FILTER (WHERE itemid = 224191) AS sum_224191,
         SUM(valuenum) FILTER (WHERE itemid = 226457) AS sum_226457
  FROM f0_uf GROUP BY stay_id
)
SELECT COUNT(*) FILTER (WHERE sum_224191 IS NOT NULL AND sum_226457 IS NOT NULL) AS n_stays_both,
       ROUND(percentile_cont(0.25) WITHIN GROUP (ORDER BY sum_226457 / NULLIF(sum_224191, 0))::numeric, 2) AS ratio_p25,
       ROUND(percentile_cont(0.50) WITHIN GROUP (ORDER BY sum_226457 / NULLIF(sum_224191, 0))::numeric, 2) AS ratio_p50,
       ROUND(percentile_cont(0.75) WITHIN GROUP (ORDER BY sum_226457 / NULLIF(sum_224191, 0))::numeric, 2) AS ratio_p75,
       ROUND(CORR(sum_224191, sum_226457)::numeric, 3) AS corr_stay_totals
FROM s
WHERE sum_224191 > 0 AND sum_226457 IS NOT NULL;

-- C4. 226457 与 CRRT 设置推算的超滤量比较：
--     超滤液(effluent) ≈ 透析液 + 置换液 + 净脱水；若 226457 ≈ effluent，则它是总流出量，不是净脱水
WITH r AS (
  SELECT stay_id, date_trunc('hour', charttime) AS h,
         AVG(valuenum) FILTER (WHERE itemid = 224154) AS dialysate_rate,
         AVG(valuenum) FILTER (WHERE itemid = 224153) AS replacement_rate,
         AVG(valuenum) FILTER (WHERE itemid = 224191) AS net_removal,
         AVG(valuenum) FILTER (WHERE itemid = 226457) AS uf_output
  FROM mimiciv_icu.chartevents
  WHERE itemid IN (224154, 224153, 224191, 226457) AND valuenum IS NOT NULL
  GROUP BY 1, 2
)
SELECT COUNT(*) AS n_hours_all_present,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY dialysate_rate)::numeric, 0)   AS med_dialysate,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY replacement_rate)::numeric, 0) AS med_replacement,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY net_removal)::numeric, 0)      AS med_net_removal,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY uf_output)::numeric, 0)        AS med_uf_output,
       ROUND(CORR(uf_output, dialysate_rate + replacement_rate + net_removal)::numeric, 3) AS corr_uf_vs_effluent_sum,
       ROUND(CORR(uf_output, net_removal)::numeric, 3)                                   AS corr_uf_vs_net
FROM r
WHERE dialysate_rate IS NOT NULL AND replacement_rate IS NOT NULL
  AND net_removal IS NOT NULL AND uf_output IS NOT NULL;

-- C5. outputevents 里是否有 CRRT 相关条目（防止重复计数）
SELECT di.itemid, di.label, COUNT(*) AS n_rows, COUNT(DISTINCT oe.stay_id) AS n_stays
FROM mimiciv_icu.outputevents oe
JOIN mimiciv_icu.d_items di USING (itemid)
WHERE di.label ~* '(crrt|cvvh|dialys|ultrafilt|fluid removal|effluent|scuf)'
GROUP BY 1, 2
ORDER BY n_rows DESC;
