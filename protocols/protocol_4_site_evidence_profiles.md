# Protocol: site evidence profiles (what a hospital's local evidence can support)

**Written:** 19 Nov 2026, before any run. Research sprint, direction "evidence reliability differs between hospitals" (see `SCIENTIFIC_INNOVATION_AND_POSITIONING.md`). Post hoc with respect to the study; simulation only; no patient-level data are read.

## Question
For a hospital that receives a frozen model update, does the reliability and informativeness of its local paired-AUROC evidence depend predictably on three deployment properties it can know: its number of patients with the outcome (events), the accuracy of its deployed model (incumbent AUROC) and how closely the update tracks the deployed model (within-class score correlation)? And how many events would each PI-CAI centre need for a calibrated release decision to be informative?

## Profiles (inputs rounded to two decimals; illustrative planning values, not estimates of truth)
| Profile | Incumbent AUROC | Correlation | n−/n+ | Source |
|---|---|---|---|---|
| RUMC | 0.70 | 0.84 | 76/32 | complete-reserve estimates |
| PCNN | 0.55 | 0.90 | 32/15 | reserve estimates |
| ZGT | 0.83 | 0.91 | 37/11 | complete-reserve estimates (descriptive; ZGT is not tested) |
| Mature model, incremental update | 0.88 | 0.92 | 76/17 | simulation study design |
| Mature model, less correlated update | 0.88 | 0.50 | 76/17 | simulation study design |

Events n+ ∈ {11, 15, 20, 30, 40, 60, 80, 120}; n− = round(ratio × n+). Margin δ = 0.05. Model: the paper's equal-variance binormal model (Section 2.5), i.e. the calibration family; results outside it are not claimed.

## Quantities
1. **Reliability of the uncalibrated test**: actual-to-nominal rejection rate at the margin at nominal levels 0.005, 0.05/3 and 0.05 (60,000 null replicates per cell).
2. **Informativeness of the calibrated test**: probability of release for a candidate truly equal to the incumbent (Δ = 0) and truly better (Δ = +0.05), at the calibrated level α/K for K = 3 sites (Holm's first step, conservative) and α = 0.05 (Holm's last step), where the calibrated critical value is the α-quantile of the null p-value distribution at the profile's true nuisance values ("oracle" calibration: a planning approximation; 20,000 replicates per alternative).
3. **Events needed** for 80 % release probability, interpolated on log n+ between grid points (reported as "> 120" if not reached).
4. **Check of the planning approximation**: at RUMC's actual design (32/76), the release probability of the full plug-in procedure (archived calibration table for 32/76, nuisance estimated in each replicate) against the oracle value, for both Δ and both levels.

## Fixed in advance
Seeds `SeedSequence([20261119, profile, n_pos, kind])`; one run; no tuning, no re-runs with other settings; every cell reported. Stopping rule: the run ends when all cells are computed. A result supports a statement only within the binormal model and the evaluated profiles.

## What each result can support
- Quantity 1 across profiles: whether the size of the error of the standard test is a predictable site property (mechanism of the paper, in deployment terms).
- Quantities 2–3: how many local events each centre needs before a release decision is informative (planning implication), and the price of multiplicity.
- Quantity 4: whether the planning approximation is adequate for the paper's procedure.
Not supported: clinical adequacy, deployment recommendations, or behaviour under ROC-shape departures.
