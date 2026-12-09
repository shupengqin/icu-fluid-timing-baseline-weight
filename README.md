# Early and later fluid balance, baseline weight and mortality in three ICU databases

Analysis code for the manuscript *"Early and later fluid balance, baseline weight and mortality in three ICU databases: a multi-cohort study with replication of a published analysis"* (Xu, Chen, Chen, Sun, Liu, Ying, Shu).

The study uses MIMIC-IV v3.1, eICU-CRD v2.0, MIMIC-III v1.4 (CareVue) and SICdb v1.0.8. It examines recorded admission weight against the first measured weight, agreement between weight change and charted fluid balance, who is weighed, how the fluid overload definition and the timing of its baseline change its association with 28-day mortality, and a replication of a published MIMIC-IV sepsis analysis.

**This repository contains code only. It contains no patient data and no derived patient-level files.** All four databases are available to credentialed users under their PhysioNet data use agreements:

- MIMIC-IV 3.1: https://physionet.org/content/mimiciv/3.1/
- eICU-CRD 2.0: https://physionet.org/content/eicu-crd/2.0/
- MIMIC-III 1.4: https://physionet.org/content/mimiciii/1.4/
- SICdb 1.0.8: https://physionet.org/content/sicdb/1.0.8/

## Requirements

- PostgreSQL (tested with 17), with each database loaded into its own PostgreSQL database:
  - `mimiciv31`: MIMIC-IV loaded with the official [mimic-code](https://github.com/MIT-LCP/mimic-code) PostgreSQL scripts, including the `mimiciv_derived` concepts (age, charlson, crrt, first_day_*, rrt, sapsii, sepsis3, sofa, vasoactive_agent, ventilation, vitalsign);
  - `eicu`: eICU-CRD tables in schema `public`;
  - `mimiciii`: MIMIC-III tables in schema `mimiciii`;
  - `sicdb`: created by the loader scripts below.
- Python 3.12+ with pandas, numpy, psycopg2, statsmodels, lifelines, scipy, matplotlib.
- R 4.x with lme4.

Connection settings are read from the standard libpq environment variables (`PGHOST`, `PGPORT`, `PGUSER`, `PGPASSWORD`); the scripts only name the database. SICdb loaders read the raw files from the folder in `SICDB_DIR`.

All derived tables are written to a schema `fluidf` in each database. SQL files are meant to be run in order with `psql -d <database> -f <file>`; some use temporary tables and must run in a single session.

## Order of execution

| Folder | Database | Content | Manuscript section |
|---|---|---|---|
| `step0/` | all | Feasibility checks; CRRT item overlap (`01c`); eICU hospitals with complete charting (`02c`); SICdb loaders (`load_sicdb_small.py`, `scan_sicdb_float.py`) | Methods: data sources, fluid balance |
| `layer1/` | MIMIC-IV | Weight–balance interval pairs (`01`), covariates (`02`), agreement (`03`), 72-h landmark cohort (`04`), fluid overload definitions and mortality (`05`, `07`), cumulative agreement and Bland–Altman figure (`06`) | Agreement; fluid overload definitions |
| `eicu/` | eICU-CRD | Same pipeline for eICU (`01`–`03`) and the infusion-pump sensitivity analysis (`04`, `05`) | Agreement; fluid overload definitions |
| `layer2/` | MIMIC-IV, eICU | Patient-day tables (`01`, `02`), code status (`04`) and mixed-effects models of who is weighed (`03_layer2_models.R`) | Who is weighed |
| `carevue/` | MIMIC-III | Admission versus first daily weight and landmark analysis in CareVue | Admission weight; baseline timing |
| `error_correction/` | MIMIC-IV, eICU, SICdb | Admission-weight error, regression calibration and SIMEX (`01`); fluid between the two weighings (`02`, `05`); fluid-adjusted baseline (`03`); early/late split at the first weighing (`04`, `06`); fixed 6-h and 12-h splits (`07`–`09`); missing values per covariate (`10`) | Baseline weight: error and timing; Supplementary Tables S4–S5 |
| `replication/` | MIMIC-IV | Replication of the published sepsis analysis (`01`, `02`) and bootstrap ratio-of-odds-ratios tests (`03`) | Replication of a published analysis |
| `sicdb/` | SICdb | Laboratory subset (`01`), landmark cohort, fluid balance and covariates (`02`), Table 1 column (`03`) | Fixed-time split (SICdb) |
| `manuscript/` | all | Table 1 and flow counts (`01_table1.py`), Figures 1 and 2 (`02_figures.py`) | Table 1, Figures 1–2 |

Notes:

- `layer2/03_layer2_models.R` reads `mimic_pt_day.csv` and `eicu_pt_day.csv` from its results folder; export them from `fluidf.pt_day` in each database first (for example `\copy fluidf.pt_day TO 'layer2/results/mimic_pt_day.csv' CSV HEADER`). These files are patient-level and must not be shared.
- `error_correction/04_early_late_balance.py` runs `03_fluid_adjusted_reference.py` first.
- `manuscript/02_figures.py` reads the result tables written by `error_correction/` and `manuscript/01_table1.py`.
- Python scripts write outputs to a `results/` folder next to each script; these folders are excluded from version control.
- Some code comments are in Chinese.

## Licence

MIT (see `LICENSE`). If you use this code, please cite the article.
