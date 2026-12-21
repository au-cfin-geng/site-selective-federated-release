# Site-selective statistical release of model updates: simulation and analysis code

> **Version 1.0.0.** BSD 3-Clause License; see [LICENSE](LICENSE).

This repository contains the simulation and statistical analysis code of the manuscript

> Geng Sun, Kim Beuschau Mouridsen. *Site-selective statistical release of federated clinical AI model updates under heterogeneous local evidence.* Manuscript submitted to the Journal of Biomedical Informatics.

It contains code, the experimental configurations with their random seeds, and instructions. It does not contain data or results. Running it reproduces the article's simulation studies from their seeds and regenerates the tables and figures computed from them. Analyses of external data need those data: the public UCI Heart Disease files, which you download yourself, and, for the PI-CAI case study, restricted inputs that are not distributed (see [Inputs](#inputs)).

## The problem

Hospitals that use a clinical AI model must decide, often at the same time and with few local patients with the outcome (events), whether to adopt a frozen update of the model. A common form of evidence is a paired non-inferiority test of the area under the ROC curve (AUROC) at each hospital (DeLong's method), with Holm's procedure across hospitals to control the family-wise error rate. Holm's procedure reads each site's test at small levels, such as 0.005 for ten sites, where the test's normal approximation can fail.

The manuscript shows by simulation that, with few events, an accurate current model and an update that closely tracks it, the standard test rejects true null hypotheses several times too often at these levels. It proposes to calibrate each site's p-value by Monte Carlo simulation under a binormal calibration model before Holm's procedure. The calibration uses the site's numbers of patients, its estimated current-model AUROC and its estimated within-class score correlation.

The manuscript then evaluates this calibration within and outside the calibration model, compares release policies, and applies the procedure to two research models at three centres of the PI-CAI prostate MRI dataset. It also simulates the evidence each centre would need. The manuscript gives the method, its assumptions and its limits; this repository gives the code behind its numbers.

## Contents

```
src/sitecal/            the method and simulation library
  core.py                 paired DeLong estimation, non-inferiority and absolute-requirement p-values, normal scores
  dgp.py                  binormal calibration model and the departures used for evaluation
  calib.py                calibration tables, calibrated (plug-in) and Berger-Boos p-values
  policies.py             evidence screen, Holm's procedure, release policies, decision-quality metrics
  federation.py           multi-site simulation with all policies applied to the same simulated data
  paths.py                locations of results and inputs; checks for missing inputs
experiments/            the studies (each writes one result file per cell or scenario)
  protocol1/              calibration tables, single-site validity, family-wise error, policy benchmark
  protocol2/              additional studies (replays, margins, misspecification, families, components)
  heart_disease/          the heart-disease example (Fed-Heart-Disease split of the UCI data)
  critical_margins/       smallest margin at which calibrated Holm releases each PI-CAI centre
  site_profiles/          site evidence profiles, full-procedure checks and parameter sensitivity (Figure 3)
  exploratory/            tail-error decomposition, ROC-slope series, independent recomputation of the headline result
  picai/                  PI-CAI analyses of patient-level predictions (need restricted inputs)
analysis/               result files -> summaries, Tables 2-4, Figures 2-3, Supplementary tables, checks of reported numbers
scripts/                smoke test, input check, comparison of two results folders
examples/picai_synthetic/  the PI-CAI scripts on synthetic inputs (demonstration only)
tests/                  unit tests (with the original implementation of DeLong and Holm as reference, tests/oracle/)
protocols/              the study protocols, as fixed before the definitive runs
data/                   where to put the inputs that are not distributed (instructions only)
docs/PICAI_INPUTS.md    the PI-CAI inputs: formats, producing scripts, what needs what
```

## Installation

Python 3.12 is required; the article's results were produced with Python 3.12.8. The dependencies are pinned to the versions that produced them (`requirements.txt`).

```bash
python3.12 -m venv .venv
source .venv/bin/activate
make install          # pip install -r requirements.txt, then this package in editable mode
make smoke-test       # unit tests and a reduced end-to-end run, about 1 minute
```

The package must be installed in editable mode (as `make install` does), because the scripts find `results/` and `data/` relative to the repository. Both locations can be changed with `make ... RESULTS=<folder> DATA=<folder>`, or with the environment variables `SITECAL_RESULTS` and `SITECAL_DATA` for single scripts. The figure scripts use the Arial font; without it, Matplotlib substitutes another font, which changes the layout but no number.

## Inputs

| Analyses | Input | Availability |
|---|---|---|
| Simulation studies: calibration tables, single-site validity, family-wise error, policy benchmark, Protocol 2 studies, site evidence profiles, exploratory studies | none, except the UCI Heart Disease files for the plasmode population that the single-site and family-wise studies use (`make protocol1` checks for them first) | reproducible from this code once the public UCI files are downloaded |
| Heart-disease example | UCI Heart Disease files | public; download them as described in [`data/heart_disease/README.md`](data/heart_disease/README.md) |
| PI-CAI case study: Table 4, critical margins, PI-CAI Supplementary tables | site-level statistics computed from two research models' patient-level predictions | not redistributed; see [`docs/PICAI_INPUTS.md`](docs/PICAI_INPUTS.md) |

`make check-inputs` reports which inputs are present. Steps that need a missing input stop with a message that names it. The PI-CAI parts of the analysis are skipped with a message, and every other table and figure is still produced.

Without the restricted PI-CAI inputs, the PI-CAI findings cannot be reproduced. `make picai-example` runs the PI-CAI scripts on synthetic inputs to show how they work; its numbers are not PI-CAI results.

## Running the studies

| Command | What it does | Time (measured, 6-core laptop, 10 workers) |
|---|---|---|
| `make test`, `make smoke-test` | unit tests; reduced end-to-end run of the library (2,000 instead of 50,000 replicates per table point; not evidence) | under 1 min |
| `make picai-example` | the PI-CAI scripts on synthetic inputs, with reduced tables (demonstration) | under 1 min |
| `make reproduce WORKERS=10` | every study with the article's settings, then `make analysis` | 5 h 20 min |
| `make analysis` | summaries, tables, figures and checks from the results in `results/` | about 1 min |
| `make compare REFERENCE=<folder>` | compares `results/` with another results folder, file by file | under 1 min |

`make reproduce` runs `protocol1`, `protocol2`, `picai-tables`, `margins`, `profiles`, `exploratory` and `analysis`, in this order; each can be run on its own. All of them use the article's settings: seeds, Monte Carlo sizes, designs and grids. Only `smoke-test` and `picai-example` use reduced settings.

Drivers skip cells whose output file exists, so an interrupted run can be resumed; delete a cell's file to recompute it. The results of a full run take about 25 MB of disk space. [REPRODUCIBILITY.md](REPRODUCIBILITY.md) gives each study's seed, replicate count, run time and outputs.

## Which command produces which result

| Item of the article | Make targets | Script (output under `results/`) |
|---|---|---|
| Table 2 (family-wise error) | `protocol1`, `protocol2`, `analysis` | `analysis/make_main_tables.py` (`manuscript_tables/table_fwer.tex`) |
| Table 3 (release policies) | `protocol1`, `protocol2`, `analysis` | `analysis/make_main_tables.py` (`manuscript_tables/table_policies.tex`) |
| Table 4 (PI-CAI; restricted inputs) | `margins`, `analysis` | `analysis/make_main_tables.py` (`manuscript_tables/table_picai.tex`) |
| Figure 2 | `protocol1`, `analysis` | `analysis/make_fig2_events.py` (`figures/fig2_events.pdf`) |
| Figure 3 | `profiles`, `analysis` | `analysis/make_fig3_site_evidence.py` (`figures/fig3_site_evidence.pdf`) |
| Supplementary tables | all | `analysis/make_supplement_tables.py` and others (`supplement_tables/`) |
| Supplementary Table S2 | `analysis` | `analysis/calc_table_s2_correlation_measures.py` (printed) |
| Numbers in the abstract and text | `analysis` | `analysis/check_reported_numbers.py` recomputes 91 reported numbers, 68 of them without the PI-CAI inputs (`tables/verified_reported_numbers.csv`) |
| Statements corrected in the revised article | `analysis` | `analysis/verify_r2_reported_claims.py` (`tables/verified_r2_claims.csv`) |

Figure 1 is a diagram of the procedure and Table 1 is text; neither involves computation.

## Random numbers

Each study has its own seed root, and each cell or scenario draws from its own stream, `numpy.random.default_rng([seed_root, index, ...])`. Results therefore do not depend on the number of worker processes or on the order in which cells finish. Two studies deliberately replay the random streams of earlier ones, for paired comparisons on identical simulated data, and verify the earlier numbers before using them.

## Scope of the authors' reproducibility tests

- A complete rerun of every simulation from its seed, with this code, in a new environment, reproduced every simulation result of the article. The rerun used an earlier release candidate (1.0.0-rc1), which differs from this release in how inputs are located and checked and in added scripts.
- For the code of this release (release candidate 1.0.0-rc2), the authors tested a fresh clone in a new environment: installation, unit tests, smoke test, representative simulations at the published settings, the analysis, the input checks and the synthetic PI-CAI example.
- They also checked this version's analysis against the archived results of the article (which are not distributed) and the corrected statements of the revised article.

All tests ran on one platform (macOS, Intel x86_64). [REPRODUCIBILITY.md](REPRODUCIBILITY.md) gives the details and the limits.

## Known limitations

- The PI-CAI results need restricted inputs (see [Inputs](#inputs)). The scoring of the PI-CAI cases with the two research models, and one descriptive step, are not part of this code; [`experiments/picai/README.md`](experiments/picai/README.md) explains why.
- Bitwise identity of reruns was established on macOS (x86_64) with Python 3.12.8 and the pinned packages. NumPy's random streams do not depend on the platform. Floating-point results can differ in the last digits on other CPUs, operating systems or package versions; `make compare` reports every difference with its size.
- Two summary tables list per-cell results in the order in which the file system lists the cell files, and one result file lists keys in the order in which parallel jobs finish. On another system the order may differ while the values stay the same; the comparison recognises this.
- This is the code of a study, kept as it was run, not a general-purpose software package. Internal experiment labels (E1-E7) and folder names of the original research workspace appear in code, comments and protocols; `src/sitecal/paths.py` and REPRODUCIBILITY.md map them to this repository.
- The method's assumptions and the limits of its validity are described in the manuscript. The calibration has no finite-sample guarantee.

## Provenance

The code was written and run with Anthropic's Claude Code under the authors' direction, as stated in the manuscript, and verified by unit tests and scripted recomputation of the reported numbers. This repository was prepared from the research code at the state of the manuscript's revised submission. The statistics, the simulations and their seeds are unchanged. The changes concern paths, input handling, imports, entry points, the package name and documentation, and are listed in [CHANGELOG.md](CHANGELOG.md).

## Citation

Please cite the article (see [CITATION.cff](CITATION.cff)). Publication details will be added when they exist.

## Licence

The code is released under the BSD 3-Clause License ([LICENSE](LICENSE)). Third-party material keeps its own terms ([THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)).
