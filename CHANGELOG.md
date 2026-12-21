# Changelog

## 1.0.0 (2026-12-21)

First public release. The code is that of 1.0.0-rc2; the licence (BSD-3-Clause) and the version were added.

## 1.0.0-rc2 (release candidate, 21 December 2026)

Code-only release candidate. The statistics, the simulations, their seeds, replicate counts and output files are unchanged.

- No data or results are distributed. The archived results, the UCI Heart Disease files and the PI-CAI site-level statistics were removed. The UCI files are downloaded from their original source (`data/heart_disease/README.md`). The PI-CAI statistics are restricted inputs (`docs/PICAI_INPUTS.md`).
- Inputs are read from `data/` or from the folder named by `SITECAL_DATA` (`make ... DATA=<folder>`). Steps that need a missing UCI file stop with a message. The PI-CAI parts of the experiments and the analysis are skipped with a message, and every other result is still produced. The margin study (Protocol 2, E7.8) computes the heart-disease federation when the PI-CAI statistics are absent.
- Added `experiments/picai/`: the analyses that computed the PI-CAI site-level statistics from patient-level predictions (development aggregates, E6, E7.10, complete reserve). Their statistics are unchanged; inputs are given as arguments.
- Added `analysis/verify_r2_reported_claims.py`, which recomputes the statements corrected in the revised article, and `scripts/check_inputs.py`.
- Added `examples/picai_synthetic/`, a demonstration of the PI-CAI scripts on synthetic inputs.
- `scripts/compare_with_reference.py` became `scripts/compare_results.py`, which compares any two results folders. `scripts/prepare_from_reference.py` and `make figures` were removed with the archived results.
- Protocol 3 (scoring of the complete PI-CAI reserve with the separate project's models) and the file-by-file source map were removed. The candidate licence for archived results was withdrawn.

## 1.0.0-rc1 (release candidate, 19 December 2026; not published)

First release candidate of the research code, at the state of the manuscript's revised submission, with the archived results.

Changes relative to the research code (no change to the statistics, the simulations, their seeds, replicate counts or output files):

- Repository layout: the scripts' paths go through `sitecal.paths`.
- The package was renamed from its internal project name to `sitecal`; imports changed accordingly.
- Entry points: `Makefile`. The Protocol 2 runner is a portable bash script that uses the Python given by `PYTHON`. Scripts that took the workspace root as an argument no longer need it. The unit tests use the bundled original implementation by default.
- The check of reported numbers runs without the manuscript text, and selects the simulation cell of one claim explicitly instead of relying on the row order of a summary table (same cell, same value).
- The Supplement table builder no longer contains the block for a standalone reference implementation that is not part of the article.
- Added `analysis/calc_table_s2_correlation_measures.py` (the calculation behind Supplementary Table S2, from the first-revision calculation script), `analysis/check_table_diagnostics.py` (the statements of Supplementary Section S4 on non-monotone tables) and `scripts/smoke_test.py`.
- Internal identifiers of the model-training runs and aggregation methods of a separate project, a person's name and an internal revision label were redacted from descriptive fields.
