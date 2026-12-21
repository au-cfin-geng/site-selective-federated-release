# PU-01 Revision Protocol R1 v1.0 — frozen before definitive experiments

**Frozen:** 27 Oct 2026, git commit recorded in `09_REPRODUCIBILITY/PROTOCOL_FREEZE.txt`. Deviations after freezing are appended in
§10, with dates and reasons. Lane: synthetic simulation + public data (UCI/FLamby Fed-Heart-Disease) + local aggregate-only
re-analysis of the already-examined PI-CAI reserve (restricted file, never exported).

## 1. Development work done before freezing (not used for claims)

- `04_STATISTICAL_METHOD/tests/`:
  - the fast paired DeLong equals the submitted implementation (max |diff| 3e-16, with and without ties);
  - DGP AUROC targets are verified;
  - monotone-transform invariance is exact;
  - Holm equals the submitted implementation.
- `04_STATISTICAL_METHOD/pilot/` (calibration family M0 only, development seeds 999/555/556/7/4242):
  - The tail inflation of the raw DeLong-Wald NI p-value varies from ≈1.1 to ≈11 over the nuisance grid (17×76 and 15×32 tables).
  - Four calibration variants were compared. Plug-in calibration was ≤ 1.02× nominal in all 12 pilot settings. Berger–Boos was
    valid but very conservative (0.00–0.76× nominal).
  - **This pilot is the basis of the method choice in §2.** All definitive experiments below use new seeds and include off-grid and
    independent mechanisms.

## 2. Methods (frozen definitions)

**Common elements:**
- Paired DeLong estimates.
- NI hypothesis H0: Δ ≤ −δ, with δ = 0.05 (primary, the original prespecified value).
- Raw one-sided Wald p-value p_raw = 1 − Φ((Δ̂ + δ)/SE).
- **Evidence screen**, identical for all site-level policies: minority-class count ≥ 15 and majority/minority ratio ≤ 6, otherwise
  R_U; a class count of zero gives R_N. This is the original rule generalised from "positives" to "the smaller class"; it is
  identical whenever positives are the minority.

**Primary revised method — calibrated Holm (P5):**
1. Evidence screen.
2. Nuisance estimate η̂ = (Â₀, ρ̂):
   - Â₀ is the incumbent AUROC;
   - ρ̂ is the pooled within-class van der Waerden normal-score correlation (Fisher-z pooled with weights n_class − 3).
3. Validity check: if η̂ lies outside the envelope E = [0.35, 0.95] × [−0.2, 0.99], the site is retained as **R_V** ("calibration not
   available").
4. Calibrated p-value p_cal = F⁺_{d,η̂}(p_raw), where:
   - F_{d,η}(u) = P(p_raw ≤ u) under model M0 (equal-variance binormal ROC; Gaussian copula; within-class correlation ρ) at the
     boundary Δ = −δ, for the site's design d = (n₊, n₋);
   - F⁺ is the one-sided 99 % Clopper–Pearson upper bound from M_cal = 50,000 null draws per grid point;
   - it is bilinear in (A₀, ρ) on the grid A₀ ∈ {0.35, 0.40, …, 0.95} × ρ ∈ {−0.2, 0, 0.2, 0.4, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 0.97, 0.99};
   - it is evaluated at the smallest tabulated u ≥ p_raw (400 log-spaced levels on [1e−5, 0.5]).
5. Holm at nominal α = 0.05 over sites passing steps 1 and 3.

**Variants (reported, not primary):**
- P5s Berger–Boos strict: p = sup over the 1 − β confidence box ∩ E of F⁺ + β, with β = 0.001.
- P5p plug-in with F̂ instead of F⁺.
- P5e envelope sup (no data-driven restriction).
- P5t Student-t(min class − 1) reference (PROT-003 Addendum D).

**Joint claim (P6):** p_joint = max(p_cal, p_abs,cal).
- p_abs,cal = F⁺_{abs,d,τ}(p_abs,raw), where p_abs,raw = 1 − Φ((Â_c − τ)/SE_c) and F_abs is the M0 null at AUROC = τ.
- Holm at 0.05.
- **τ = 0.70 is a hypothetical illustration, not a clinical threshold.**

**Comparators:**
- P0a: all-sites-must-pass, matched (each p_raw ≤ 0.025, every site eligible).
- P0b: all-sites at its own IUT level (each p_raw ≤ 0.05).
- P0c: all-sites calibrated (each p_cal ≤ 0.05, every site eligible and inside E).
- P1: independent local NI (p_raw ≤ 0.05).
- P1c: local calibrated (p_cal ≤ 0.05).
- P2: Bonferroni nominal (p_raw ≤ 0.05/m).
- P2c: Bonferroni calibrated.
- P3: nominal Holm 0.05.
- P4: original Holm α_eff = 0.025.
- PG: pooled federation gate (pooled paired DeLong NI on all estimable sites' patients, p ≤ 0.05; release at all K sites).

**R_D:** an eligible site that is not released and has Δ̂ + 1.96·SE < −δ.

## 3. E1 — Calibration tables (calibration family M0 only)

- Seed root 20261102 (stream `default_rng([seed, n₊, n₋, iA, iρ, 1000δ])`).
- NI tables at δ = 0.05 for designs (canonical, symmetric in the two classes): 15×32, 15×45, 17×76, 20×20, 20×60, 25×75, 30×90,
  33×56, 35×105, 40×120, 45×135, 48×56, 50×150.
- Margin tables δ ∈ {0.02, 0.08, 0.12} for 15×45.
- Absolute tables for the same 13 designs, τ ∈ {0.50, 0.55, …, 0.90}, M = 50,000.

## 4. E2 — Component-level validity map (independent evaluation)

- Seed root 20261103.
- Mechanisms:
  - M0 at off-grid nuisance values;
  - 12 independent mechanisms: uneq_var_b0.6, uneq_var_b1.5, crossing_roc, class_rho_pos_low, class_rho_neg_low, t3_copula, clayton,
    clayton_survival, ties_round20, floor_mass0.4, mixture_casemix, bi_t3;
  - plasmode_heart (empirical);
  - monotone_logistic (invariance check).
- Designs: 15×32, 17×76, 25×75, 50×150.
- Nuisance: A₀ ∈ {0.62, 0.78, 0.88}, ρ ∈ {0.5, 0.92} (off-grid values). The plasmode uses its empirical values.
- M = 60,000 null draws per cell. Infeasible mechanism/parameter combinations are skipped and listed.
- **Outputs:**
  - size/nominal of p_raw at 0.05/j and 0.025/j, j = 1…10;
  - size/nominal of p_cal, p_bb, p_plug, p_env, p_t at 0.05/j;
  - abstention (R_V) rate;
  - identity-based all-boundary Holm FWER for m = 2…10 (raw 0.05, raw 0.025, p_cal 0.05; R_V treated as non-rejection, approximation flagged).
- **Plasmode population.** All 740 Fed-Heart-Disease records, with paired out-of-fold scores from 5-fold stratified CV (seed 0).
  - Incumbent-type model: L2-logistic regression (C = 0.01) on standardised features.
  - Candidate-type model: HistGradientBoosting (max_depth 3, learning_rate 0.05, max_iter 200, random_state 0).
  - The candidate is degraded to the boundary by calibrated Gaussian noise on probit ranks (`dgp.make_plasmode_spec`).

## 5. E3 — Direct family-level error control (independent evaluation)

- Seed root 20261104; M = 20,000 per cell; all policies on shared draws.
- **(a)** The original 60-cell grid (design as in the submission; configurations all-B, one-B, several-B, B + inferior, NE-excluded).
- **(b)** The 48 eligible fresh cells: 20×20 and 25×75 × A₀ {0.65, 0.85} × ρ {0.3, 0.8} × K {2, 4, 7} × {all-B, several-B}.
- **(c)** Mechanism stress families:
  - mechanisms: M0, uneq_var_b0.6, crossing_roc, class_rho_neg_low, clayton_survival, ties_round20, mixture_casemix, bi_t3,
    plasmode_heart;
  - designs 17×76 and 25×75; A₀ = 0.85; ρ = 0.9; K ∈ {5, 10}; all-boundary.
- **Outputs:**
  - FWER with Wilson CI;
  - per-site power for Δ = +0.05 sites (where defined);
  - mean adoption.

## 6. E4 — Decision-quality policy benchmark

- Seed root 20261105; M = 10,000 per scenario; all policies on shared draws; mechanism M0 unless stated.
- **S1–S8:** the submitted eight scenarios (A0 0.75, ρ 0.6), unchanged.
- **New scenarios** (A0 = incumbent AUROC, ρ = 0.8 unless stated):
  - **D1 benefit–harm mix:** K = 6, all 25×75, A0 0.75, Δ = (+0.06, +0.04, 0, −0.03, −0.06, −0.10).
  - **D2 non-inferior but not beneficial:** K = 5, all 30×90, A0 0.75, Δ = (−0.03, −0.02, −0.01, 0, 0).
  - **D3 poor absolute performance:**
    - K = 4; designs (15×32, 17×76, 25×75, 30×90); A0 (0.55, 0.80, 0.60, 0.85); Δ (+0.07, +0.02, +0.06, +0.01);
    - candidate AUROC (0.62, 0.82, 0.66, 0.86), so adequate at τ = 0.70 only at sites 2 and 4.
  - **D4 insufficient evidence:** K = 5, designs (8×24, 12×36, 15×45, 30×90, 50×150), A0 0.75, Δ = +0.03 all.
  - **D5 large heterogeneous federation:**
    - K = 15;
    - designs: 15×45, 20×60, 25×75, 30×90, 40×120, 50×150, 10×30, 12×100, 15×45, 20×60, 25×75, 30×90, 40×120, 50×150, 17×76;
    - Δ: −0.08, −0.05, −0.02, 0, +0.02, +0.04, +0.06, −0.05, +0.03, −0.03, +0.05, 0, −0.06, +0.02, −0.05;
    - A0 cycling 0.65, 0.75, 0.85; ρ 0.85.
  - **D6 high correlation, high AUROC:** K = 7, all 25×75, A0 0.85, ρ 0.95, Δ = (−0.05, −0.05, −0.05, +0.03, +0.03, +0.03, +0.03).
  - **D7 varying AUROC:** K = 4, all 30×90, A0 (0.60, 0.70, 0.80, 0.90), Δ (+0.04, +0.02, 0, −0.02).
  - **D8 PI-CAI-like:**
    - K = 3: 17×76 (A0 0.79), 15×32 (A0 0.55), and one site with 0 positives (R_N); ρ 0.9;
    - (Δ_RUMC, Δ_PCNN) ∈ {(−0.05, −0.05), (0, 0), (+0.02, +0.07), (−0.08, +0.07), (+0.02, −0.08)}.
  - **D9 heart-disease-like:**
    - K = 4: 48×56 (A0 0.80), 33×56 (A0 0.80), and two R_U sites (15×1, 10×35); ρ 0.8;
    - Δ ∈ {(−0.05, −0.05), (0, 0), (+0.05, +0.05), (+0.05, −0.08)}.
  - **Misspecification replicates:** D1, D3, D8 (third Δ pair) under crossing_roc and ties_round20.
  - **Margin family:** the submitted 16-cell margin design re-run for P0a, P3, P4, P5 with δ-specific tables.
- **Metrics:** `policies.metrics` (correct, beneficial, neutral, erroneous releases; FWER; missed beneficial; adoption; family
  adoption; realised gain; harm burden; inadequate releases at τ = 0.70) and `policies.retention_reasons`.
- **Risk-matched frontier:** α ∈ {0.005, 0.01, 0.025, 0.05, 0.10} for P1, P2, P3, P5 on the same draws.
  - Risk axis: worst-case FWER over S1–S8, D1–D9.
  - Benefit axis: mean beneficial-release rate over the scenarios that contain beneficial sites.

## 7. E5 — Fed-Heart-Disease clinical evaluation (independent public multicentre data)

- **Data:** UCI Heart Disease processed files (CC BY 4.0; sha256 in `07_…/raw_uci/SHA256SUMS.txt`), with FLamby preprocessing and the
  official FLamby per-centre split (random_state 43) replicated exactly. 740 records:
  - Cleveland 199/104;
  - Hungary 172/89;
  - Switzerland 30/16;
  - Long Beach VA 85/45 (train/test).
- **Incumbent:** L2-logistic regression trained on Cleveland training data only ("single-centre model").
- **Candidate:** L2-logistic regression trained on the pooled training data of all four centres ("multicentre update"; the pooled
  solution of the convex objective that federated averaging targets).
- **Tuning:** C ∈ {0.001, 0.01, 0.1, 1, 10, 100} by 5-fold stratified CV AUROC (seed 0) on the respective training data only.
  Standardisation uses the respective training statistics.
- **Release evaluation** on each centre's held-out test split only:
  - all policies, δ = 0.05;
  - P6 with hypothetical τ = 0.70;
  - critical margins;
  - critical τ (largest τ for which the calibrated absolute test passes at level 0.05/m);
  - reasons for retention.
- **Split-variation analysis** (descriptive): 200 re-drawn per-centre stratified 66/34 splits (seeds 1–200), models refitted and
  retuned each time; decision frequencies by site and policy.

## 8. E6 — PI-CAI post-review aggregate re-analysis (restricted data, local only)

- **Input:** `FINAL_RESERVE_JOINED_PREDICTIONS.csv` (sha256 `b4d2435f…`), read locally by script only. Only aggregates are printed.
- **Per eligible site:**
  - n₊/n₋;
  - each model's AUROC with exact DeLong SE and logit 95 % CI;
  - Δ̂, SE, p_raw (must reproduce the published values);
  - ρ̂ with CI;
  - tie fractions;
  - p_cal, p_bb;
  - decisions under all policies;
  - critical margins;
  - calibrated absolute p over the τ grid and the critical τ.
- **Label:** post-review retrospective analysis of the previously examined reserve. The frozen decisions are unchanged.

## 9. Primary criteria and pre-declared hypotheses

- **C1 (validity, calibration family):** P5 has no cell with Wilson lower bound > 0.05 in E3(a) and E3(b).
- **C2 (independent validity):** for each mechanism, report the max FWER (E3c) and the component inflation (E2). "Robust under
  mechanism X" is claimed only if no E3(c) cell for X has a Wilson lower bound > 0.05 and no E2 cell has a calibrated tail size above
  1.2× nominal at 0.05/j with a 95 % lower bound above nominal.
- **C3 (power):** mean per-site power of P5 vs P4 over the 24 power cells of E3(a), as a paired difference with its MC SE.
- **C4 (decision quality):** per-scenario metrics with paired MC SEs; frontier.
- **Hypotheses** (any outcome will be reported):
  - H1: C1 holds.
  - H2: P4 has ≥ 1 E3(b) cell with point FWER > 0.05.
  - H3: P5 mean power ≥ P4 on E3(a).
  - H4: P5 worst FWER in E3(c) ≤ P4 worst FWER in E3(c).
  - H5: P1 has FWER > 0.05 in boundary-heavy scenarios; PG releases at a harmed site in D1/D5; P0a/P0b/P0c have the fewest
    beneficial releases whenever K ≥ 3 or any site is ineligible.
  - H6: P6 retains PCNN-like low-AUROC sites (R_C) more often than P5 releases them.

## 10. Deviation log

1. **2026-10-27 13:40 CET, before any E4 run:** D9 specification completed. The two R_U sites (designs 15×1 and 35×10) have true
   Δ = +0.03 (beneficial but untestable) in every D9 variant, and A0 = 0.80. The text in §6 did not state their Δ (an omission found
   when the freeze commit failed to include an intended clarification).
