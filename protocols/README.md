# Study protocols

The protocols as fixed before the definitive runs of each study. They are records of the study and use its internal labels: E1-E7 for the experiments, the folder names of the original research workspace (mapped to this repository in `src/sitecal/paths.py` and `REPRODUCIBILITY.md`), and "submitted" for the manuscript's original submission.

| File | Supplement | Content |
|---|---|---|
| `protocol_1_simulation_studies.md` | S1-S7, S11 | calibration tables, single-site validity, family-wise error, policy benchmark, heart-disease example, re-analysis of the original PI-CAI cohort (E1-E6) |
| `protocol_2_additional_simulation_studies.md` | S3, S5-S9 | Berger-Boos coverage, absolute test and joint claims, upper edge of the calibration range, between-grid families, class-specific correlation, misspecified scenarios, replays, critical margins (E7) |
| `protocol_4_site_evidence_profiles.md` | S13 | site evidence profiles |
| `protocol_5_profile_checks_and_sensitivity.md` | S13 | full-procedure checks and parameter sensitivity of the profiles |
| `protocol_6_tail_error_decomposition.md` | S5 | exploratory decomposition of the tail error |
| `protocol_7_roc_slope_series.md` | S5 | exploratory ROC-slope series |

Protocol 3 (scoring and analysis of the complete PI-CAI reserve) is not included, because it documents the scoring of restricted data with the models of a separate project; its analysis is implemented in `experiments/picai/analyze_full_reserve.py`.
