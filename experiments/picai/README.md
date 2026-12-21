# PI-CAI analyses of patient-level predictions

These scripts computed the site-level statistics of the PI-CAI case study from the two research models' patient-level predictions. They ran on the computer that holds those predictions. The predictions are restricted and not distributed, so the scripts cannot be run from this repository alone. They are included so that the computation can be read and, with access to the inputs, repeated. Input formats and outputs are described in [`docs/PICAI_INPUTS.md`](../../docs/PICAI_INPUTS.md).

| Script | Study | Writes (in `data/picai_aggregates/`) |
|---|---|---|
| `picai_development_aggregates.py` | development-set counts, correlations and 90%-sensitivity thresholds (Protocol 1) | `development/picai_dev_aggregates.json` (from its standard output) |
| `run_e6_picai.py` | re-analysis of the original cohort (Protocol 1, E6) | `original_cohort/e6_picai_aggregate.json` |
| `run_e7_picai_operating_points.py` | operating points with paired differences (Protocol 2, E7.10) | `operating_points/e7_10_picai_operating_points.json` |
| `analyze_full_reserve.py` | analysis of the complete 203-case reserve (post hoc) | `complete_reserve/full_reserve_aggregate.json`, `complete_reserve/reproduction_checks.json` |

Run them in this order, after `make protocol1 picai-tables`, which build the calibration tables they read. They refuse to overwrite an existing output file.

## What was changed for this repository

The statistical code is as it was run. The following changed:

- Inputs are given as arguments instead of the fixed locations and internal run names of the original computer.
- Outputs go to `data/picai_aggregates/`.
- The library is imported under its public name, `sitecal`.
- The fixed SHA-256 prefix of the original input file is computed from the input instead (E6) or reported as a note (E7.10).
- In `analyze_full_reserve.py`, the case manifest of the separate model-training project is replaced by a case-metadata table with the same five fields. Check R3, which re-executed that project's earlier analysis code, is not included (see `docs/PICAI_INPUTS.md`).

## Not included

| Step | Why |
|---|---|
| Scoring of the reserve cases with the two research models | It runs the model code and checkpoints of a separate project, which are not part of this study's code. Its output is the patient-level predictions used above. |
| Descriptive comparison of cancers with and without an expert lesion delineation | It reads the case manifest and data-loader code of the separate project. Its output is `complete_reserve/delineation_groups_aggregate.json`. |
| Audit of the reserve's label sets | It was not used for any reported result. |

The synthetic example in `examples/picai_synthetic/` runs the four scripts on synthetic inputs.
