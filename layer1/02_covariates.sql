-- =====================================================================
-- 方向F 第一层：分层变量（依赖 01_build_pairs.sql 生成的 fluidf.windows）
--   窗口层面：最高体温、袢利尿剂、有创通气
--   患者层面：年龄、性别、BMI、术后、首日 SOFA、28 天死亡
-- =====================================================================

-- 窗口层面
DROP TABLE IF EXISTS fluidf.win_cov;
CREATE TABLE fluidf.win_cov AS
WITH tmax AS (
  SELECT w.wtype, w.wid, MAX(v.temperature) AS tmax_c
  FROM fluidf.windows w
  JOIN mimiciv_derived.vitalsign v
    ON v.stay_id = w.stay_id AND v.charttime > w.t_start AND v.charttime <= w.t_end
  WHERE v.temperature BETWEEN 30 AND 45
  GROUP BY 1, 2
),
loop AS (
  SELECT DISTINCT w.wtype, w.wid
  FROM fluidf.windows w
  JOIN mimiciv_icu.inputevents ie
    ON ie.stay_id = w.stay_id AND ie.starttime < w.t_end AND ie.endtime > w.t_start
  WHERE ie.itemid IN (221794, 228340, 229639)          -- furosemide / furosemide 250/50 / bumetanide
),
vent AS (
  SELECT DISTINCT w.wtype, w.wid
  FROM fluidf.windows w
  JOIN mimiciv_derived.ventilation v
    ON v.stay_id = w.stay_id AND v.starttime < w.t_end AND v.endtime > w.t_start
  WHERE v.ventilation_status IN ('InvasiveVent', 'Tracheostomy')
)
SELECT w.wtype, w.wid,
       t.tmax_c,
       (l.wid IS NOT NULL) AS loop_diuretic,
       (v.wid IS NOT NULL) AS invasive_vent
FROM fluidf.windows w
LEFT JOIN tmax t USING (wtype, wid)
LEFT JOIN loop l USING (wtype, wid)
LEFT JOIN vent v USING (wtype, wid);

-- 患者层面
DROP TABLE IF EXISTS fluidf.pt_cov;
CREATE TABLE fluidf.pt_cov AS
WITH svc AS (
  SELECT DISTINCT ON (c.stay_id) c.stay_id, s.curr_service
  FROM fluidf.cohort c
  JOIN mimiciv_hosp.services s ON s.hadm_id = c.hadm_id AND s.transfertime <= c.intime + INTERVAL '12 hours'
  ORDER BY c.stay_id, s.transfertime DESC
)
SELECT c.stay_id, c.subject_id, c.hadm_id, c.age, p.gender, c.first_careunit, c.los_h,
       aw.adm_wt_kg,
       h.height AS height_cm,
       aw.adm_wt_kg / NULLIF((h.height / 100.0) ^ 2, 0) AS bmi,
       svc.curr_service,
       (svc.curr_service IN ('CSURG', 'VSURG', 'TSURG', 'SURG', 'NSURG', 'ORTHO', 'PSURG', 'ENT', 'GU', 'TRAUM')) AS surgical,
       sofa.sofa AS sofa_d1,
       COALESCE(COALESCE(adm.deathtime, p.dod::timestamp) <= c.intime + INTERVAL '28 days', false) AS death_28d,
       (adm.hospital_expire_flag = 1) AS hosp_death
FROM fluidf.cohort c
JOIN mimiciv_hosp.patients p USING (subject_id)
JOIN mimiciv_hosp.admissions adm ON adm.hadm_id = c.hadm_id
LEFT JOIN fluidf.adm_wt aw USING (stay_id)
LEFT JOIN mimiciv_derived.first_day_height h USING (stay_id)
LEFT JOIN mimiciv_derived.first_day_sofa sofa USING (stay_id)
LEFT JOIN svc USING (stay_id);

SELECT COUNT(*) AS n, ROUND(AVG(surgical::int), 3) AS frac_surg, ROUND(AVG((bmi >= 30)::int), 3) AS frac_obese,
       ROUND(AVG(death_28d::int), 3) AS mort28, COUNT(bmi) AS n_bmi
FROM fluidf.pt_cov;
SELECT wtype, COUNT(*) AS n, ROUND(AVG((tmax_c >= 38.3)::int), 3) AS frac_fever,
       ROUND(AVG(loop_diuretic::int), 3) AS frac_loop, ROUND(AVG(invasive_vent::int), 3) AS frac_vent
FROM fluidf.win_cov GROUP BY 1;
