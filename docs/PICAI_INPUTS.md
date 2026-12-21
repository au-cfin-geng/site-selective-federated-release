# PI-CAI inputs

The article applies the release procedure to two research models at three centres of the public PI-CAI prostate MRI dataset (RUMC, PCNN and ZGT). The PI-CAI results depend on the two models' predictions for the PI-CAI cases. The models and their predictions are not public, and the PI-CAI images are not redistributed. This repository therefore contains the statistical code of the PI-CAI analyses but none of their inputs or results. The exact PI-CAI findings of the article can be reproduced only with access to those original inputs. The public PI-CAI dataset alone is not enough, because the two research models are not public.

Without the inputs, the PI-CAI steps are skipped with a message, and every other step runs.

## Two levels of input

1. **Patient-level predictions** (restricted). From these, the scripts in `experiments/picai/` compute site-level statistics.
2. **Site-level statistics.** Seven JSON files in `data/picai_aggregates/`, read by the experiments and the analysis.

### Patient-level inputs of `experiments/picai/`

All files are CSV with a header row.

| Input | Columns | Used by |
|---|---|---|
| Development predictions, one file per model (candidate, incumbent) | `case_id`, `site_id`, `y_true` (0/1), `y_score` | `picai_development_aggregates.py` |
| Joined predictions, original cohort: the 140 scored cases (RUMC 17 with / 76 without clinically significant cancer, PCNN 15 / 32), which for cases with cancer required an expert lesion delineation | `case_id`, `site_id`, `y_true` (0/1), `candidate_y_score`, `incumbent_y_score` | `run_e6_picai.py`, `run_e7_picai_operating_points.py`, `analyze_full_reserve.py --original-joined` |
| Joined predictions, complete reserve: 203 cases (RUMC 32/76, PCNN 15/32, ZGT 11/37) | as above | `analyze_full_reserve.py --complete-joined` |
| Case metadata of the reserve cases | `case_id`, `patient_id`, `mri_date` (YYYY-MM-DD), `human` (true if the case was eligible for the original analysis; for a case with cancer, an expert lesion delineation exists in the original public labels), `isup` (case-level ISUP grade group) | `analyze_full_reserve.py --cases` |

The definitions of the cohorts, the scores and the thresholds are in the article (Section 2 and Supplementary Section S10) and in Protocol 1 (section 8, E6) and Protocol 2 (E7.10).

The predictions themselves come from scoring each case with the two frozen research models. The model code, the checkpoints and the scoring script belong to a separate project and are not part of this repository.

### Site-level statistics in `data/picai_aggregates/`

The structure of each file is exactly what its producing script writes; the scripts are the reference for every field.

| File | Content | Produced by | Read by |
|---|---|---|---|
| `development/picai_dev_aggregates.json` | per-site class counts, within-class normal-score correlations and tie fractions on development data; thresholds for 90% development sensitivity | `experiments/picai/picai_development_aggregates.py` | `experiments/picai/*`, `analysis/check_reported_numbers.py` |
| `original_cohort/e6_picai_aggregate.json` | per-site statistics of the original cohort (counts, AUROCs with intervals, paired difference and standard error, correlations, uncalibrated, calibrated and Berger-Boos p-values, absolute-requirement p-values, operating points), release decisions of all policies, critical margins of the uncalibrated procedures | `experiments/picai/run_e6_picai.py` | `run_e7_picai_operating_points.py`, `analyze_full_reserve.py`, `experiments/protocol2/run_e7_margins.py`, `analysis/make_main_tables.py`, `make_case_table.py`, `make_supplement_tables.py`, `check_reported_numbers.py` |
| `operating_points/e7_10_picai_operating_points.json` | sensitivity and specificity at the development thresholds, with paired differences | `experiments/picai/run_e7_picai_operating_points.py` | `analyze_full_reserve.py`, `analysis/make_supplement_tables.py` |
| `complete_reserve/full_reserve_aggregate.json` | the same statistics for the complete reserve, recomputed statistics of the original cohort, selection by delineation provenance, sensitivity to repeated examinations | `experiments/picai/analyze_full_reserve.py` | `experiments/critical_margins/run_k6_critical_margins.py`, `analysis/make_main_tables.py`, `make_supplement_tables.py`, `check_reported_numbers.py` |
| `complete_reserve/reproduction_checks.json` | checks that the complete-reserve analysis reproduces the original-cohort statistics (R4), and the result of re-executing the earlier analysis code (R3) | `experiments/picai/analyze_full_reserve.py` (R3 not included, see below) | `analysis/make_supplement_tables.py` |
| `complete_reserve/FULL_RESERVE_EXECUTION_LOG.json` | record of the scoring of the complete reserve (class counts, input checks, rescoring of earlier cases) | the scoring step (not distributed) | `analysis/make_supplement_tables.py` |
| `complete_reserve/delineation_groups_aggregate.json` | descriptive comparison of cancers with and without an expert lesion delineation (counts, grade groups, MRI years, lesion volumes) | a descriptive step that reads the separate project's case manifest (not distributed) | `analysis/make_supplement_tables.py`, `check_reported_numbers.py` |

## What needs what

| Result | Needs |
|---|---|
| Table 4 of the article | `e6_picai_aggregate.json`, `full_reserve_aggregate.json`, and the critical margins of `make margins` (which need `full_reserve_aggregate.json`) |
| Critical margins of the calibrated procedures (`make margins`; Supplementary Section S9) | `full_reserve_aggregate.json` |
| PI-CAI federation of the margin study (E7.8) | `e6_picai_aggregate.json`; without it, only the heart-disease federation is computed |
| PI-CAI Supplementary tables (Section S10) | all seven files |
| Claims about PI-CAI in `analysis/check_reported_numbers.py` | all seven files |
| Calibration tables for the RUMC design 32/76 (`make picai-tables`) | nothing: they depend only on the design counts |
| Site evidence profiles (`make profiles`) | nothing: the centres' published point estimates and 95% limits enter as simulation parameters |

With the patient-level inputs, the four scripts in `experiments/picai/` regenerate the first five files. Table 4, the critical margins and the PI-CAI part of the margin study can then be reproduced. The Supplementary PI-CAI tables also need the last two files, which come from steps that are not distributed, and the table script checks the result of check R3. They can therefore be reproduced only with the complete set of seven files as used for the article.

### Check R3

The original complete-reserve analysis also re-ran the analysis code of the earlier scoring run on its stored predictions and compared the results byte for byte (R3; passed). That code belongs to the separate model-training project, so `analyze_full_reserve.py` here records R3 as not run.

## Synthetic example

`examples/picai_synthetic/` runs the four scripts on synthetic inputs of the same structure, in a temporary folder. It shows how the scripts are called and that they run. Its numbers are not PI-CAI results and must not be used as such.

## Data source and terms

The PI-CAI public training and development dataset is available from its original source: A. Saha, J. J. Twilt, J. S. Bosma, et al., *The PI-CAI challenge: public training and development dataset*, Zenodo, version v2.0 (2022), https://doi.org/10.5281/zenodo.6624726, licence CC BY-NC 4.0. Labels: https://github.com/DIAGNijmegen/picai_labels. Study: A. Saha et al., Lancet Oncology 25 (2024) 879-887. The data were used for non-commercial academic research.
