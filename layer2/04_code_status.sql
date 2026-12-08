-- =====================================================================
-- 第二层补充（MIMIC-IV）："从未被称重"的患者是否更多转为舒适治疗 / DNR？
--   称重密度分组与 03_layer2_models.R 相同：第 1–6 天中至少 3 天在 ICU；
--   密集 ≥ 2/3，稀疏 0–2/3，无 = 0
--   code status（chartevents 223758）：第 0–6 天内任何一次记录为 Comfort measures only / 任何 DNR 或 DNI
-- =====================================================================

DROP TABLE IF EXISTS fluidf.pt_density;
CREATE TABLE fluidf.pt_density AS
SELECT stay_id, COUNT(*) AS n_days, AVG(weighed::int) AS frac,
       CASE WHEN AVG(weighed::int) = 0 THEN 'none'
            WHEN AVG(weighed::int) < 2.0 / 3 THEN 'sparse' ELSE 'dense' END AS grp
FROM fluidf.pt_day
WHERE icu_day BETWEEN 1 AND 6
GROUP BY stay_id
HAVING COUNT(*) >= 3;

DROP TABLE IF EXISTS fluidf.code_status;
CREATE TABLE fluidf.code_status AS
SELECT c.stay_id,
       BOOL_OR(ce.value = 'Comfort measures only') AS cmo,
       BOOL_OR(ce.value <> 'Full code')            AS dnr_any,
       MIN(ce.charttime) FILTER (WHERE ce.value = 'Comfort measures only') AS cmo_time
FROM fluidf.cohort c
JOIN mimiciv_icu.chartevents ce ON ce.stay_id = c.stay_id
WHERE ce.itemid = 223758
  AND ce.charttime < c.intime + INTERVAL '7 days'
GROUP BY c.stay_id;

SELECT p.grp, COUNT(*) AS n,
       ROUND(100.0 * AVG(COALESCE(cs.cmo, false)::int), 1)     AS pct_cmo_d0_6,
       ROUND(100.0 * AVG(COALESCE(cs.dnr_any, false)::int), 1) AS pct_dnr_any_d0_6,
       ROUND(100.0 * AVG((cs.stay_id IS NULL)::int), 1)         AS pct_no_code_status_charted,
       ROUND(100.0 * AVG(pc.death_28d::int), 1)                 AS mort28,
       ROUND(100.0 * AVG(pc.death_28d::int) FILTER (WHERE NOT COALESCE(cs.cmo, false)), 1) AS mort28_excl_cmo
FROM fluidf.pt_density p
JOIN fluidf.pt_cov pc USING (stay_id)
LEFT JOIN fluidf.code_status cs USING (stay_id)
GROUP BY p.grp ORDER BY 1;
