# Reproducibility

This file covers:
- every study: how to run it, its random seeds and Monte Carlo sizes, where its output goes and how long it took;
- which inputs each part needs;
- how two results folders are compared;
- what the authors verified, and where the article's revised text and the code's outputs differ.

## Tested environment

- Hardware and system: macOS (Darwin 25.6.0, x86_64) on an Intel Core i7-9750H (6 cores, 12 threads) with 16 GB of memory.
- Software: CPython 3.12.8 with NumPy 1.26.4, SciPy 1.17.1, pandas 3.0.2, scikit-learn 1.8.0 and Matplotlib 3.10.8 (all packages and versions: `requirements.txt`), installed from PyPI into a new virtual environment.
- The article's results were produced on the same computer with the same Python and package versions.

## Studies

Run all of them with `make reproduce WORKERS=10`, or step by step with the make targets below, in this order. Every simulation cell or scenario has its own random stream, `numpy.random.default_rng([seed_root, indices...])`, so results do not depend on the number of workers. Drivers skip cells whose output exists. Run times are wall-clock times of the complete rerun described below (10 worker processes).

| Make target | Study (Supplement) | Script(s) | Seed root; replicates | Inputs | Output under `results/` | Run time |
|---|---|---|---|---|---|---|
| `protocol1` | Calibration tables: 13 designs at margin 0.05, 3 margin tables, 13 absolute-requirement tables (S4) | `experiments/protocol1/run_e1_tables.py` | 20261102; 50,000 per grid point | none | `calibration_tables/` | 36 min (all of `protocol1`) |
| | Heart-disease example: resampling population, main analysis, 200 resplits (S11) | `experiments/heart_disease/run_e5_heart.py` | cross-validation seed 0; resplit seeds 1-200 | UCI files | `heart_disease/` | |
| | Single-site validity, 340 cells (S5) | `experiments/protocol1/run_e2_validity.py` | 20261103; 60,000 | UCI files (4 plasmode cells) | `protocol1/validity/e2_cells/` | |
| | Family-wise error, 144 cells (S6) | `experiments/protocol1/run_e3_family.py` | 20261104; 20,000 | UCI files (plasmode population, read by every cell) | `protocol1/validity/e3_cells/` | |
| | Policy benchmark, 46 scenarios (S7) | `experiments/protocol1/run_e4_benchmark.py` | 20261105; 10,000 | none | `protocol1/policy_benchmark/e4_scenarios/` | |
| `protocol2` | Table diagnostics; margin translation; replays of the policy benchmark (matched-risk frontier, bootstrap) and of the family-wise error streams; critical margins; misspecified scenarios; joint claims, between-grid and least favourable families; Berger-Boos coverage, absolute test, upper edge, class-specific correlation; heart disease with cholesterol 0 as missing (S3-S9, S11) | `experiments/protocol2/run_all_e7.sh`, `experiments/heart_disease/run_e7_heart_chol.py` | 20261201 (replays reuse 20261104 and 20261105 and verify every earlier number first); 10,000-100,000 | UCI files; the PI-CAI federation of the margin study needs the PI-CAI statistics | `protocol2/` | 2 h 39 min |
| `picai-tables` | Calibration tables for the design of the complete PI-CAI reserve at RUMC, 32/76 (S4, S10) | `experiments/protocol1/build_full_reserve_tables.py` | 20261102; 50,000 | none (design counts only) | `calibration_tables/` | 4 min |
| `margins` | Critical margins of the calibrated procedures, both PI-CAI cohorts (S9, Table 4) | `experiments/critical_margins/run_k6_critical_margins.py` | 20261201; 50,000 | PI-CAI statistics | `critical_margins/` | 2 min |
| `profiles` | Site evidence profiles; full-procedure checks and parameter sensitivity (S13, Figure 3) | `experiments/site_profiles/run_site_evidence_profiles.py`, `run_fig3_checks_and_sensitivity.py` | 20261119, 20261120; 60,000 null / 20,000 alternative | none | `site_profiles/`, `site_profile_checks/` | 48 min |
| `exploratory` | Tail-error decomposition; ROC-slope series (three Protocol 1 cells reproduced first); independent recomputation of the headline tail error (S5) | `experiments/exploratory/` | 20261121; 20261122; 2026112201; 400,000 / 60,000 / 400,000 | none | `tail_mechanism/`, `slope_series/`, `independent_check/` | 1 h 10 min |
| `analysis` | Summaries, Tables 2-4, Figures 2-3, Supplementary tables, check of the reported numbers and of the statements corrected in the revised article | `analysis/` | deterministic | results of the steps above; PI-CAI parts need the PI-CAI statistics | `tables/`, `manuscript_tables/`, `supplement_tables/`, `figures/`, summaries | 1 min |

The steps of `analysis` that run on their own and print their results are `analysis/calc_table_s2_correlation_measures.py` (Supplementary Table S2) and `analysis/check_table_diagnostics.py` (the statements of Supplementary Section S4 on non-monotone tables).

Order matters in one place: the table diagnostics of Protocol 2 read every calibration table at margin 0.05 in `calibration_tables/`. In the original runs they covered the 13 designs of Protocol 1, because the 32/76 table was built later; `make reproduce` keeps that order.

The PI-CAI analyses of patient-level predictions (`experiments/picai/`) are not part of `make reproduce`, because their inputs are restricted; see `docs/PICAI_INPUTS.md`.

## Inputs that are not distributed

- **UCI Heart Disease files.** These are public; `data/heart_disease/README.md` says where to download them. `make protocol1` stops at its start if they are missing.
- **PI-CAI site-level statistics.** These are not redistributed (`docs/PICAI_INPUTS.md`). Without them:
  - the critical margins of `make margins` are skipped;
  - the margin study of `make protocol2` computes the heart-disease federation only;
  - `make analysis` skips Table 4, the PI-CAI Supplementary tables and the PI-CAI rows of the case table.

  It still produces every other table and figure, checks 68 of the 91 reported numbers, and checks 17 of the 18 corrected statements of the revised article. Every skipped step prints a line that starts with `SKIPPED`.

## Comparing two results folders

`make compare REFERENCE=<folder>` (or `scripts/compare_results.py --reference <folder> [--results <folder>]`) checks every file of the reference folder against the file of the same name in the results folder:

| Status | Meaning |
|---|---|
| `identical` | byte-for-byte equal (or JSON/CSV/NPZ content exactly equal) |
| `equal_runtime` | equal after removing the recorded run time (`seconds`) and the development flag `smoke` |
| `equal_content` | figure: same text and same rendering at 72 dpi; only the embedded creation date differs |
| `equal_rows_reordered` | same rows in another order (file-system listing order) |
| `equal_without_text_check` | the number-check table: equal except for the search of the manuscript text, which runs only where the manuscript's sections are available |
| `numeric_diff` | numbers differ; the largest absolute and relative differences are reported |
| `different`, `missing` | content differs, or the file is not in the results folder |
| `not_compared` | a figure PDF that differs in bytes could not be compared, because `pdftotext` and `pdftoppm` (Poppler) are not installed |

No tolerance is applied silently. No reference results are distributed with this repository. Comparing figure PDFs needs Poppler's `pdftotext` and `pdftoppm` on the PATH.

## Verification by the authors

The authors' archived results of the article contain 2,530 result files: the 2,527 files that the code regenerates, and the console logs of three original runs (`*run_log.txt`), which are kept for information and not compared. They are not distributed. The following tests were run.

1. **Complete rerun of every simulation from its seed** (19 December 2026; `make reproduce WORKERS=10` of the previous release candidate, 1.0.0-rc1, in a new environment; 5 hours 20 minutes).
   - All 2,527 result files were regenerated with identical content: 307 byte for byte, 2,217 equal apart from the recorded run time, the 2 figure PDFs with identical text and rendering, and the number-check table equal apart from the text search. No number differed, by any amount, so no numerical tolerance was needed.
   - The replays of the Protocol 1 random streams verified every earlier number. The ROC-slope series reproduced its three Protocol 1 cells exactly. The independent recomputation of the headline result gave 1.76, 2.30 and 4.82 times nominal.
   - All 91 reported numbers of the abstract and main text were recomputed from the new results.
   - The rerun used the earlier candidate's code. The statistics and simulation code of this release are the same. This release changes how inputs are located and checked, removes the archived results and data, and adds scripts. Its own tests follow.
2. **Fresh clone of release candidate 1.0.0-rc2**, whose code this release contains unchanged (21 December 2026, new virtual environment, no inputs and no results present).
   - **Installation and tests.** `make install`, `make test` and `make smoke-test` passed.
   - **Missing inputs.** `make check-inputs` and the stop messages of the steps that need missing inputs worked as described above.
   - **Representative studies at the published settings, without any archived file.** The calibration tables of one Protocol 1 design (15/32, at margin 0.05 and for the absolute requirement) and of the 32/76 design (`make picai-tables`) were built, and single-site validity cells of the 15/32 design were simulated with the new tables. Every file was compared with the archived file of the same name.
   - **Analysis on supplied simulation outputs.** `make analysis` ran on the archived simulation outputs, supplied as a results folder, once with and once without the PI-CAI statistics.
   - **Corrected statements.** The check of the statements corrected in the revised article passed.
   - **Synthetic PI-CAI example.** `make picai-example` ran.
   - The outcomes are listed in the next section.
3. **PI-CAI scripts.** The scripts in `experiments/picai/` were adapted for this repository: input and output paths changed, the statistics did not. On synthetic inputs, the adapted development-aggregate, E6 and E7.10 scripts gave outputs identical to the original scripts; the complete-reserve analysis reproduced E6 and E7.10 (its check R4). They were not rerun on the restricted inputs.

## Outcomes of the fresh-clone test

| Test | Time | Result |
|---|---|---|
| `make install` (pinned packages from PyPI) | 33 s | passed |
| `make test` | 18 s | passed: paired DeLong equal to the original implementation to 3.3×10⁻¹⁶ (2.8×10⁻¹⁶ with ties); Holm identical; the evaluation mechanisms reach their AUROC targets |
| `make smoke-test` | 28 s | passed |
| Missing inputs | seconds | `make check-inputs` listed the missing UCI files and PI-CAI statistics; `make protocol1`, `run_e5_heart.py` and `run_e3_family.py` stopped with a message naming the missing input; `make margins` skipped its PI-CAI step; `make analysis` without results stopped and named the make targets to run; `make compare` without a reference printed its usage |
| Calibration tables 15/32 (margin 0.05 and absolute requirement) and 32/76 (`make picai-tables`), from scratch at the published settings | 1.8 min and 4.7 min | identical to the archived tables (4 of 4) |
| 18 single-site validity cells of the 15/32 design, simulated with these tables (60,000 replicates each; eight processes) | 16 s | equal to the archived cells apart from the recorded run time (18 of 18) |
| `make analysis` on the archived simulation outputs, with the PI-CAI statistics | 53 s | 2,527 result files: 2,524 byte for byte, the 2 figure PDFs with identical text and rendering, the number-check table equal apart from the text search; 91 of 91 reported numbers; 18 of 18 corrected statements |
| The same without the PI-CAI statistics (UCI files present; the margin study rerun without them) | 20 s | every simulation and heart-disease result identical (2,084 files byte for byte, 2 figures in content); the PI-CAI steps announced as skipped and their 434 files not produced; 7 files that combine PI-CAI and other results differ only in their PI-CAI parts; 68 of 68 checked numbers; 17 of 17 checked statements (the PI-CAI one skipped) |
| `make picai-example` | 27 s | passed; the complete-reserve analysis reproduced E6 and E7.10 on the synthetic inputs |
| Independence | — | no absolute or private path in the clone; no tracked file changed by the tests; tests run with an empty home folder |

## Where the revised article and the code's outputs differ

The code regenerates the outputs of the runs reported in the article as they were, including table captions. While the code was prepared for release, the text of the article was checked against these outputs, and several descriptive statements and captions were corrected or clarified in the revised article; the response to the reviewers lists them. `analysis/verify_r2_reported_claims.py` recomputes each corrected statement from the results.

Where the code writes text, the following places therefore show the submitted wording. In each case the numbers are the same:

- Table 2 of the article: two phrases of the caption (which settings lie at or between the values used to build the calibration tables). Written by `analysis/make_main_tables.py`.
- Supplementary Tables S3 and S4: the definition of FWER$_{10}$ in the captions. Written by `analysis/make_supplement_tables.py`.
- Supplementary Table S29: the Monte Carlo standard error, 0.06-0.14 in the revised caption. The generator writes "about 0.06".
- Supplementary Table S1, hypothesis on the joint rule: the revised text refers to all eight non-inferior but inadequate sites of the benchmark. `analysis/check_protocol_criteria.py` evaluates five of them; the stated percentages hold over all eight.
- Supplementary Section S6, variant that keeps abstaining sites in Holm's family: the revised text gives 0.0522 for the families between grid values and 0.0545 for the least favourable settings. `analysis/make_protocol2_tables.py` computes the first.

## From the research workspace to this repository

The study was run in a workspace whose folders were named after revision stages, and its protocols and code comments use internal experiment labels. `src/sitecal/paths.py` maps each workspace location to its place here.

| Label in protocols and code | Supplement | Here |
|---|---|---|
| E1 calibration tables | S4 | `experiments/protocol1/run_e1_tables.py` |
| E2 single-site validity | S5 | `experiments/protocol1/run_e2_validity.py` |
| E3 family-wise error | S6 | `experiments/protocol1/run_e3_family.py` |
| E4 policy benchmark | S7 | `experiments/protocol1/run_e4_benchmark.py` |
| E5 heart-disease example | S11 | `experiments/heart_disease/run_e5_heart.py` |
| E6 PI-CAI original cohort (restricted inputs) | S10 | `experiments/picai/run_e6_picai.py` |
| E7.1-E7.11 additional studies (Protocol 2) | S3, S5-S9, S11 | `experiments/protocol2/`, `experiments/heart_disease/run_e7_heart_chol.py`, `experiments/picai/run_e7_picai_operating_points.py` (E7.10) |
| K6 critical margins | S9 | `experiments/critical_margins/` |
| Complete PI-CAI reserve (post hoc) | S10 | `experiments/picai/analyze_full_reserve.py` |
| Protocols 4-5 | S13 | `experiments/site_profiles/` |
| Protocols 6-7 | S5 | `experiments/exploratory/` |

Protocol 3 (scoring and analysis of the complete PI-CAI reserve) is not included, because it documents the scoring with the separate project's models; its analysis part is implemented in `experiments/picai/analyze_full_reserve.py`.

## Platform notes

- Bitwise identity was established on the platform listed above. NumPy random streams are platform-independent, but floating-point results can differ in the last digits on other CPUs, operating systems or package versions; the comparison reports any such difference with its size.
- Two summary tables list per-cell results in the order in which the file system lists the cell files, and one result file lists keys in the order in which parallel jobs finish. On another system the order can differ while the values are identical.
- The figure scripts use the Arial font; without it the layout changes, the numbers do not.
