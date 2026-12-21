# Protocol PU01-R1-E7 v1.0 — post-review additions (frozen before any E7 run)

**Status:** written after the internal final review (`10_FINAL_SCIENTIFIC_REVIEW/`), before any E7 computation. It is frozen together with its driver code by a git commit recorded in `PROTOCOL_E7_FREEZE.txt`.

**Scope:**
- E7 adds analyses that the three internal reviewers judged necessary. Every E7 result is a **post-review addition**, not part of the frozen R1 protocol, and is labelled as such.
- E7 does not change the primary method (P5), its tables, its level, the margin, the evidence screen or any E1–E6 result.
- Every outcome is reported, favourable or not (Supplement S14).

**Notation.** 𝒢 denotes the calibration family (called 𝓜₀ in protocol R1 and in the first revision draft; renamed to avoid a clash with the incumbent model M₀): equal-variance binormal ROC curves and a Gaussian copula with one within-class correlation ρ (`dgp.make_spec("binormal_gauss", …)`).

**Environment.** `/usr/local/bin/python3` (Python 3.12.8, NumPy 1.26.4, SciPy 1.17.1, pandas 3.0.2, scikit-learn 1.8.0), the interpreter that ran E1–E6. The calibration tables in `04_STATISTICAL_METHOD/tables/` are used unchanged. The library `pu01rev` is imported unchanged.

**Code and outputs.** Drivers in `04_STATISTICAL_METHOD/e7/` and two clinical drivers in `07_CLINICAL_VALIDATION/`. All outputs go to `12_E7_POST_REVIEW/`; no E7 code writes into an E1–E6 output folder. One JSON file per cell or scenario, written atomically, so runs can be resumed.

**Development tests before the freeze (not evidence).** Smoke runs with at most 400 replicates per cell use seed root 99 and write outside the workspace. They check code paths and timing only. The replay code of E7.6 and E7.7 is checked against the original E3/E4 drivers on seed root 99, never on the evidence streams, both with one chunk and with several chunks per cell (chunk size 150 at 400 replicates). An independent code review of all E7 drivers against this protocol was completed before the freeze; its confirmed findings were fixed.

## Random streams

- New seed root **20261201**. Experiment E7.k uses streams `[20261201, k, ...cell indices]`.
- Two deliberate exceptions **replay** earlier streams to add paired quantities on identical draws:
  - E7.6 replays the 24 main E4 scenarios (root 20261105);
  - E7.7 replays the 24 power cells of E3(a) (root 20261104).
  - Verification criterion for both: the replay must reproduce the stored E3/E4 FWER, power and decision metrics exactly. If it does not, the replay is reported as failed and its paired quantities are not used.
- Cell indices are 0-based positions in the lists written below, in the order written.
- E7.9 draws no Monte Carlo numbers. It reuses the official FLamby split and E5's 200 resplit seeds (1–200), so that it is paired with E5 split by split.

## Common definitions

- Margin δ = 0.05, α = 0.05, evidence screen, envelope E = [0.35, 0.95] × [−0.2, 0.99], calibration tables and all p-values (p_raw, p_cal, p_bb, p_plug, p_env, p_t, p_abs,raw, p_abs,cal) exactly as in protocol R1 §2 and `pu01rev`.
- Level sets: L₀₅ = {0.05/j : j = 1, …, 10}; L₀₂₅ = {0.025/j : j = 1, …, 10}.
- Size ratio at level a: (replicates with p ≤ a) / (M·a), with a 95% Wilson interval for the rejection rate.
- **Criterion V** (component validity; the component half of R1 C2): a test is *valid in a cell* unless, at some level a ∈ L₀₅, its size ratio exceeds 1.2 **and** the Wilson lower bound of its rejection rate exceeds a.
- **Criterion F** (family validity; R1 C1 applied per cell): a policy *controls the FWER in a cell* unless the Wilson lower bound of its FWER exceeds 0.05. Point estimates above 0.05 are counted and reported separately.
- **P5m** (new sensitivity variant; reported, never primary): Holm at 0.05 over all screen-eligible sites, with p = p_cal at sites whose η̂ lies inside E and p = 1 at abstaining sites. Its tested set is fixed by design, so Proposition 1 applies to it without conditioning on η̂.
- **Joint-claim error** of P6 (τ = 0.70): a release at a site where Δ ≤ −δ or θ_c ≤ τ (tolerance 1e−12). The joint-claim FWER is the probability of at least one such release.
- **Paired Monte Carlo SE** of a contrast between two policies: the standard deviation of the per-replicate difference divided by √M, computed on shared draws.

## Experiments

**E7.1 Coverage of the strict variant's nuisance box** (calibration family 𝒢 at the NI boundary).
- Mechanism `binormal_gauss` at Δ = −0.05.
- Designs (index d): 15×32, 17×76, 25×75, 50×150, 33×56, 48×56 (the E2 designs and the two testable heart-disease designs).
- A₀ (index a): 0.62, 0.78, 0.88, 0.92, 0.94. ρ (index r): 0.50, 0.92, 0.96, 0.98. All values are off the calibration grid; A₀ ≥ 0.92 and ρ ≥ 0.96 extend the E2 map to the upper corner of E.
- M = 100,000 per cell; stream `[20261201, 1, d, a, r]`; 120 cells.
- Outputs per cell:
  - coverage of the confidence box C (both intervals contain the true (A₀, ρ)) with a Wilson interval, nominal 1 − β = 0.999; each marginal coverage, nominal 0.9995;
  - size ratios of p_raw at L₀₅ ∪ L₀₂₅, and of p_cal, p_bb, p_plug and p_env at L₀₅;
  - abstention rate (η̂ outside E) and the size ratios of p_cal, p_bb and p_plug conditional on η̂ ∈ E;
  - mean and quartiles of ρ̂ and Â₀.
- Deterministic table diagnostics (no random numbers): for the 13 E1 designs at δ = 0.05, the ratio F⁺/F̂ at the tabulated level used for each a ∈ L₀₅, at every grid node with F̂ > 0; and the number of grid nodes at which F̂ is not monotone in ρ (a local maximum between neighbouring ρ nodes), at u = 0.005.
- Reporting rule: Proposition 2(b) is restated as conditional on box coverage, on F⁺ ≥ F at the nodes used, and on the grid bracketing. Every cell whose coverage has a Wilson upper bound below 0.999 is listed. P5s is described as empirically valid within 𝒢 only if criterion V holds in every E7.1 cell.

**E7.2 Absolute-adequacy test at its boundary** (validity of p_abs,cal and of joint claims).
- (a) Component map of the single-model test with the candidate exactly at θ_c = τ.
  - Mechanisms (index g): binormal_gauss, uneq_var_b0.6, uneq_var_b1.5, crossing_roc (candidate binormal slope 0.7), bi_t3, ties_round20, floor_mass0.4, mixture_casemix.
  - Each cell is built as `dgp.make_spec(g, τ + 0.05, −0.05, 0.5)`, so that the candidate's population AUROC is exactly τ; only the candidate's scores enter the test. Infeasible combinations are skipped and listed. For floor_mass0.4 at τ = 0.60 the continuous part of the candidate's score would need an AUROC of 0.33, below chance; as in E2 (continuous part ≤ 0.5), these six cells are omitted as implausible.
  - Designs (index d): 15×32, 17×76, 25×75, 50×150, 33×56, 48×56. τ (index t): 0.60, 0.70, 0.80.
  - M = 60,000; stream `[20261201, 2, 0, g, d, t]`; 144 cells.
  - Outputs: size ratios of p_abs,raw and p_abs,cal at L₀₅ ∪ L₀₂₅; criterion V for p_abs,cal at L₀₅, and the same rule at the single level 0.025 used for the critical τ.
- (b) Joint-claim family error of P6.
  - Boundary site: θ_c = 0.70 and Δ = +0.05 (A₀ = 0.65), so that the adequacy null holds at its boundary while non-inferiority holds. Adequate site: θ_c = 0.80 and Δ = +0.05 (A₀ = 0.75). ρ = 0.8 throughout.
  - Configurations (index c): all_abs_boundary (all K sites at the boundary); one_abs_boundary (site 0 at the boundary, all others adequate).
  - Mechanisms (index g): binormal_gauss, uneq_var_b0.6, uneq_var_b1.5, crossing_roc, bi_t3, ties_round20, mixture_casemix. Designs (index d): 17×76, 25×75. K (index k): 3, 5, 10.
  - M = 20,000; stream `[20261201, 2, 1, g, d, k, c]`; 84 cells.
  - Outputs: joint-claim FWER of P6 with a Wilson interval and criterion F; release rate of P6 at adequate sites; the same quantities for P5 for reference (P5 makes no adequacy claim).

**E7.3 Evidence envelope and off-grid stress tests.**
- (a) Component map at the upper corner of E for the 12 independent E2 mechanisms (index g, in this order): uneq_var_b0.6, uneq_var_b1.5, crossing_roc, class_rho_pos_low, class_rho_neg_low, t3_copula, clayton, clayton_survival, ties_round20, floor_mass0.4, mixture_casemix, bi_t3. Δ = −0.05.
  - Designs (index d): 15×32, 17×76, 25×75, 50×150. A₀ (index a): 0.78, 0.92, 0.94. ρ (index r): 0.96, 0.98.
  - M = 60,000; stream `[20261201, 3, 0, g, d, a, r]`; 288 cells (infeasible combinations skipped and listed). 𝒢 at these points is covered by E7.1.
  - Outputs as E2: size ratios of p_raw, p_cal, p_bb, p_plug and p_env; abstention rate; size ratios conditional on η̂ ∈ E; criterion V.
- (b) Family-level stress at off-grid nuisance values (the E3(c) design moved off the grid).
  - Nuisance points (index n): (A₀, ρ) = (0.78, 0.92) and (0.92, 0.98).
  - Mechanisms (index g): binormal_gauss, uneq_var_b0.6, crossing_roc, class_rho_pos_low, class_rho_neg_low, clayton_survival, ties_round20, mixture_casemix, bi_t3. This is the E3(c) set with class_rho_pos_low added; the plasmode is omitted because it has no A₀ or ρ parameter.
  - Designs (index d): 17×76, 25×75. K (index k): 5, 10.
  - Configurations (index c): all_boundary (every Δ = −0.05); boundary_plus_inferior (as in E3: sites k < ⌊K/2⌋ at Δ = −0.05, the others at Δ = −0.10).
  - M = 20,000; stream `[20261201, 3, 1, n, g, d, k, c]`; 144 cells.
  - Policies: every site-level policy of R1 (P1, P1c, P2, P2c, P3, P4, P5, P5s, P5p, P5e, P5t), the all-sites rules and PG, plus P5m.
  - Outputs: FWER with Wilson interval and criterion F per policy; per-site release rates.
  - Check of assumption A2 (monotonicity in Δ): in each boundary_plus_inferior cell, the mean release rate of P5 at the inferior sites minus that at the boundary sites, with its paired MC SE. A2 is regarded as contradicted in a cell if this difference exceeds +2 SE.

**E7.4 Class-specific dependence (`class_rho_pos_low`) and case mix.**
- (a) Component map of class-specific dependence.
  - Mechanism: within-class correlation ρ in negatives and ρ − g in positives. g = 0.4 is the E2 mechanism `class_rho_pos_low`; g = 0.2 and g = 0.6 are added here. Implemented by setting `rho_pos` of `dgp.make_spec("class_rho_pos_low", …)` to ρ − g in the driver (no library change).
  - Designs (index d): 15×32, 17×76, 25×75. A₀ (index a): 0.55, 0.62, 0.70. ρ (index r): 0.80, 0.92. g (index h): 0.2, 0.4, 0.6.
  - M = 60,000; stream `[20261201, 4, 0, d, a, r, h]`; 54 cells.
  - Outputs and criterion as E7.3(a).
- (b) Family-level families at the two worst calibrated E2 cells and at the E3(c) nuisance values. Combinations (index s), in this order:
  0. class_rho_pos_low (g = 0.4), (A₀, ρ) = (0.62, 0.92), design 15×32;
  1. the same, design 17×76;
  2. mixture_casemix, (0.62, 0.92), design 15×32;
  3. the same, design 17×76;
  4. class_rho_pos_low, (0.85, 0.90), design 17×76 (completing E3(c));
  5. the same, design 25×75.
  - K (index k): 5, 10; all_boundary; M = 20,000; stream `[20261201, 4, 1, s, k]`; 12 cells.
  - Policies, outputs and criterion as E7.3(b).

**E7.5 Misspecified boundary-null scenarios** (E4 scenarios that contain true nulls at the margin).
- Base scenarios (index s): D6_high_corr_high_auroc, D8_picai_like_1, D9_heart_like_1, with designs, A₀, Δ and ρ exactly as in E4 (`run_e4_benchmark.scenarios()`).
- Mechanisms (index g): crossing_roc, ties_round20 (the two E4 misspecification mechanisms), uneq_var_b0.6, class_rho_pos_low, mixture_casemix.
- M = 10,000; chunk 2,000; stream `[20261201, 5, s, g]`; 15 scenarios; the 16 R1 policies and P5m on shared draws.
- Outputs: `policies.metrics` for every policy; paired differences against P5 with paired MC SEs; joint-claim FWER of P6; retention reasons of P5.
- Criterion F per policy, with counts of scenarios with point FWER > 0.05 and with Wilson lower bound > 0.05.

**E7.6 Replay of the 24 main E4 scenarios: frontier, calibrated Bonferroni and paired uncertainty.**
- Replays the families `original` and `new` of `run_e4_benchmark.scenarios()` (stream indices 0–23 under root 20261105), with M = 10,000, chunk 2,000 and the same sequence of `federation.simulate` calls. Every added quantity is computed from the same per-replicate statistics and draws no random numbers.
- Verification (pre-condition for all E7.6 results): for all 24 scenarios and all 16 policies, every number stored in the scenario JSON under `metrics`, `frontier`, `paired_vs_P5` and `retention_reasons` is reproduced to within 1e−12 (absolute), and in every chunk the added frontier releases at α = 0.05 (and P3 at 0.025) equal the corresponding policy masks of `policies.apply_policies`. A failure is reported, and the E7.6 quantities of that scenario are not used.
- Frontier procedures: P1, P1c, P2, P2c, P3 (P4 is P3 at 0.025), P5 and P5s. Levels A_f = {0.001, 0.0025, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.06, 0.07, 0.08, 0.10, 0.15, 0.20} (they contain the five R1 levels; the two lowest ensure that every procedure's frontier reaches a risk below 0.05).
- For each procedure and level, as in `analyze_e4.py`: risk = worst-case FWER over the 24 scenarios; benefit = mean beneficial-release rate over the scenarios that contain beneficial sites.
- Matched-risk benefit B_X(t): the benefit of procedure X interpolated linearly along its frontier at risk t (both axes are non-decreasing in the level on shared draws). B_X(t) is undefined if t lies outside the risks X attains on A_f.
- Primary contrast: B_P5(0.05) − B_P2c(0.05). Secondary contrasts: B_P5(0.05) − B_X(0.05) for X ∈ {P1, P1c, P2, P3, P5s}, and every contrast again at t = the risk of P5 at α = 0.05 (the comparison reported in R1).
- Uncertainty: nonparametric bootstrap of replicates within each scenario, paired across procedures and levels; 2,000 resamples; stream `[20261201, 6]`. Percentile 95% intervals for risk, benefit and every contrast. A contrast is computed over the resamples in which it is defined, and the number of such resamples is reported. The bootstrap stream is new; the replay root only regenerates the archived draws.
- Leave-one-scenario-out: every contrast is recomputed 24 times, each time without one scenario on both axes. The minimum, the maximum and the values without D6 are reported.
- Interpretation rule: P5 is said to release more AUROC-improving updates than X at matched risk only if the bootstrap interval of the contrast excludes 0; otherwise the two are described as not distinguishable.
- Also reported: per scenario, paired differences P5 − X with paired MC SEs for beneficial, erroneous, neutral, correct and inadequate releases, for all 16 policies and P5m; the joint-claim FWER of P6; per-site release rates and retention reasons in D5_large_heterogeneous_K15 (to explain the P5 versus P4 difference there).

**E7.7 Replay of the 24 power cells of E3(a): paired power difference** (the C3 quantity required by R1).
- Replays the cells of block `a_original_grid` with configuration `one_boundary_rest_ok` or `several_boundary` from `run_e3_family.cells()`, with their stored streams `[20261104, i]`, M = 20,000 and chunk 2,000.
- Verification: the stored FWER, power and adoption of every policy are reproduced to within 1e−12 (absolute). A failure is reported, and the paired SE of that cell is not used.
- Outputs per cell: mean per-site power (release rate at the Δ = +0.05 sites) of P5 and P4 and their per-replicate paired difference with its MC SE; the same for P5 − P2c and P5s − P4. Over the 24 cells: the mean paired difference with SE = √(Σ SE²)/24, since cells are independent.

**E7.8 Margin-specific calibration: critical margins of the calibrated rule.**
- Sites: the four testable case-study sites, from their archived aggregates only: RUMC (17×76) and PCNN (15×32) from `e6_picai_aggregate.json`; Cleveland (48×56) and Hungary (33×56) from `e5_heart_main.json`. The restricted PI-CAI file is not read.
- Margins: δ ∈ D = {0.005, 0.010, …, 0.100} (20 values).
- p_raw(δ) = 1 − Φ((Δ̂ + δ)/SE); p_cal(δ) = F⁺ at the site's design, η̂ and margin δ, by the R1 rule (bilinear plug-in, next tabulated level, 99% upper bound).
- Tables: at δ = 0.05, the frozen E1 tables. At every other δ, 𝒢 null tables built with `calib.null_pvalues` (M = 50,000, the E1 size) at the four grid nodes that bracket each site's η̂. The plug-in reads no other node, so this is equivalent to building the full grid. Stream `[20261201, 8, n₊, n₋, iA, iρ, round(10⁴δ)]`, with iA and iρ indices in the global R1 grid.
- Check: at δ = 0.05 the recomputed p_cal equals the archived value at each site.
- Outputs per federation (PI-CAI: RUMC and PCNN; Fed-Heart-Disease: Cleveland and Hungary) and per δ: p_raw, p_cal and the decisions of P5 (Holm at 0.05), P1c (each site at 0.05, unadjusted) and P2c (each site at 0.05/2).
- Critical margin δ*_X(site): the interval (δ_{j−1}, δ_j] in which the decision of X first becomes release as δ increases over D. Non-monotone decision paths are reported as such.

**E7.9 Fed-Heart-Disease cholesterol coding** (public data; sensitivity analysis of E5).
- The number of records with cholesterol recorded as 0 is counted and reported by centre and split.
- Variant (i): cholesterol = 0 recoded as missing and imputed with one value, the median of the observed values in the pooled training records of all four centres in that split, applied to every record of that split and to both models. Variant (ii): cholesterol removed from both models.
- Everything else as in E5: models, tuning, test splits, policies, P6 with τ = 0.70 and the critical τ. Official split, and the 200 resplits with seeds 1–200.
- Outputs: per site and policy, the decisions on the official split; per site, release frequencies and quantiles of Δ̂ over the resplits; differences from E5.

**E7.10 PI-CAI operating points with paired differences** (restricted reserve, read locally; aggregate output only; post-review).
- Input: the restricted joined reserve predictions already analysed in E6 (SHA-256 prefix `b4d2435f`, verified before use).
- At the thresholds fixed on development data in E6: each model's sensitivity and specificity with exact 95% intervals (reproducing E6), the paired differences candidate − incumbent with Newcombe's hybrid score interval for paired proportions (method 10, with the continuity-corrected correlation coefficient), and the difference expressed per 100 patients with and per 100 without the outcome.
- No discordant counts, case identifiers or other small-cell tables are written.

**E7.11 Missed-cancer translation of the margin** (deterministic calculation, no random numbers).
- Equal-variance binormal model; incumbent AUROC A₀ ∈ {0.70, 0.75, 0.80, 0.85}; candidate AUROC A₀ − 0.05.
- With the threshold fixed at 90% incumbent sensitivity, the candidate's sensitivity at the same specificity, and the resulting additional missed cancers per 100 patients with the outcome. This complements the false-positive translation of Supplement S11.

**Not performed in E7.**
- A PI-CAI sensitivity analysis including the 26 reserve cases without human-expert lesion delineations (RUMC 15, ZGT 11). No predictions were ever generated for these cases, and the images and models are not on this machine. A read-only script that prints only aggregate counts (site × case-level label × delineation source) is provided for the authors to run on the data host. The manuscript reports the issue and its structural consequences, without new numbers.
- Any change to the primary method, its tables, its level, the margin or the evidence screen.

## Outputs, analysis and reporting

- Output folders under `12_E7_POST_REVIEW/`: `e7_1_box/`, `e7_2a_abs/`, `e7_2b_joint/`, `e7_3a_corner/`, `e7_3b_family/`, `e7_4a_classdep/`, `e7_4b_family/`, `e7_5_scenarios/`, `e7_6_replay_e4/`, `e7_7_replay_e3/`, `e7_8_margins/`, `e7_9_heart_chol/`, `e7_10_picai_oppoints/`, `e7_11_translation/`, and `logs/` (start and end times of every run).
- Every cell or scenario file records its stream, M and run time.
- `12_E7_POST_REVIEW/analyze_e7.py` writes CSV summaries, evaluates criteria V and F and the A2 check, and builds the E7 tables and figures for Supplement S14. All results are reported there, including failures, infeasible cells and failed replays.
- Wording commitments, fixed now:
  - "Valid" or "controls the FWER" is used only for the region where the corresponding criterion holds in every evaluated cell, and the region is named.
  - Theoretical statements (Propositions 1–3) are stated with all their conditions. Monte Carlo results are described as empirical.
  - Results outside 𝒢 or off the calibration grid are described as such; on-grid results are labelled on-grid.

## Freeze and deviations

- This protocol and the E7 drivers are committed together before any definitive E7 run. `PROTOCOL_E7_FREEZE.txt` records that commit.
- Deviations after the freeze are appended below, with time and reason, before the affected run whenever possible. Every run is executed once; no result is discarded.

## Deviation log

None at the time of freezing.
