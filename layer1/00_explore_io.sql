-- 第一层准备：核对 MIMIC-IV 出入量条目结构（不建表，只查询）

-- X1. inputevents 的 statusdescription（Rewritten 需剔除）
SELECT statusdescription, COUNT(*) FROM mimiciv_icu.inputevents GROUP BY 1 ORDER BY 2 DESC;

-- X2. ingredientevents 与 inputevents 的对应关系：同一 orderid 下，各 ingredient 的体积与 inputevents 体积比较
WITH ie AS (
  SELECT orderid, itemid, ordercategoryname, amount, amountuom
  FROM mimiciv_icu.inputevents
  WHERE stay_id IN (SELECT stay_id FROM mimiciv_icu.icustays ORDER BY stay_id LIMIT 3000)
    AND statusdescription <> 'Rewritten'
),
ig AS (
  SELECT g.orderid, di.label AS ingr, SUM(g.amount) AS ingr_amount
  FROM mimiciv_icu.ingredientevents g
  JOIN mimiciv_icu.d_items di USING (itemid)
  WHERE g.stay_id IN (SELECT stay_id FROM mimiciv_icu.icustays ORDER BY stay_id LIMIT 3000)
    AND g.amountuom ILIKE 'ml'
    AND g.statusdescription <> 'Rewritten'
  GROUP BY 1, 2
)
SELECT ie.ordercategoryname, (ie.amountuom ILIKE 'ml') AS input_in_ml, ig.ingr,
       COUNT(*) AS n_orders,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY ig.ingr_amount / NULLIF(sub.amt_ml, 0))::numeric, 3) AS med_ratio_ingr_to_input_ml
FROM (SELECT orderid, MAX(ordercategoryname) AS ordercategoryname, MAX(amountuom) AS amountuom,
             SUM(amount) FILTER (WHERE amountuom ILIKE 'ml') AS amt_ml
      FROM ie GROUP BY orderid) sub
JOIN ie ON ie.orderid = sub.orderid
JOIN ig ON ig.orderid = sub.orderid
GROUP BY 1, 2, 3
HAVING COUNT(*) > 200
ORDER BY 1, 2, 4 DESC;

-- X3. outputevents 条目
SELECT oe.itemid, di.label, COUNT(*) AS n_rows, COUNT(DISTINCT oe.stay_id) AS n_stays,
       ROUND(percentile_cont(0.5) WITHIN GROUP (ORDER BY oe.value)::numeric, 0) AS med_value
FROM mimiciv_icu.outputevents oe
JOIN mimiciv_icu.d_items di USING (itemid)
GROUP BY 1, 2
ORDER BY n_rows DESC;

-- X4. 体温、利尿剂、通气条目
SELECT itemid, label, linksto FROM mimiciv_icu.d_items
WHERE label ~* '(furosemide|lasix|bumetanide|bumex|torsemide|ethacrynic|chlorothiazide)'
   OR itemid IN (223761, 223762)
ORDER BY itemid;

SELECT ventilation_status, COUNT(*) FROM mimiciv_derived.ventilation GROUP BY 1;
