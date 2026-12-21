# Protocol: Figure 3 / Supplement S13 — full-procedure checks and parameter sensitivity

**Written:** 20 Nov 2026, before any run. Final evidence-strengthening round (brief "Final Evidence Strengthening and Manuscript Polish", issues A, B, D and E; patch opportunity B1–B3). Simulation only, within the binormal calibration family. No patient-level data are read; the only clinical inputs are the aggregate estimates already reported in Table 4.

This protocol extends `16_CLINICAL_AI_SPRINT/research/PROTOCOL_SITE_EVIDENCE_PROFILES.md` (19 Nov). That run is not repeated and none of its cells changes.

## Questions
1. **Policy versus test (issue A).** Below 15 patients with the outcome, the evidence screen keeps the incumbent. The 19 Nov curves show the calibrated *test's* rejection probability at 11 events. This is not a probability of release under the complete policy.
   - Resolution: report release probabilities only for designs that pass the screen.
   - Show the screened-out range explicitly.
   - No computation is needed.
2. **Oracle versus full procedure (issue B).** The planning curves take the critical value from the profile's true incumbent AUROC and correlation. The actual procedure estimates both at the site, reads the calibration table at the estimates (with its Monte Carlo upper bound), and also requires the estimates to lie inside the calibration range. How far does the planning approximation differ from the full procedure, beyond the single 19 Nov check at RUMC 32/76?
3. **Parameter uncertainty (issue E).** Each centre's AUROC and correlation are estimated from few patients. How sensitive are the planning numbers to that uncertainty? The planning numbers are the events needed for 80% release probability, and the reliability of the uncalibrated test.

## Computations

### C1. Full-procedure checks at two further designs (chosen to contrast with RUMC)
| Check | Profile (incumbent AUROC, correlation) | Design n+/n− | Why | Calibration table |
|---|---|---|---|---|
| F1 | Accurate model, close update (0.88, 0.92) | 17/76 | Largest tail error of the standard test; the paper's flagship scenario; demanding for estimation | archived `04_STATISTICAL_METHOD/tables/ni_17x76_d050.npz` |
| F2 | ZGT (0.83, 0.91) | 50/168 (ZGT's ratio 37/11) | Near ZGT's 80% planning threshold (about 50 events at 0.05/3) | new nodes for 50x168 (see below) |

**Steps for each check:**
- Use true differences Δ ∈ {−0.05 (null, at the margin), 0, +0.05}.
- Simulate 20,000 sites per Δ from the binormal model, with the candidate's AUROC equal to the incumbent's plus Δ.
- Apply the full procedure to each simulated site:
  1. The evidence screen, which both designs pass.
  2. The paired DeLong p-value at δ = 0.05.
  3. Estimate the incumbent AUROC and the pooled within-class normal-score correlation.
  4. The calibration-range check: AUROC in 0.35–0.95 and correlation in −0.2 to 0.99.
  5. The plug-in calibrated p-value F⁺ at the estimates (`NITable.plugin`, upper=True).
- Release at levels 0.05/3 and 0.05 if the site is inside the range and the calibrated p-value is at or below the level.

**Comparator.** The oracle planning value at the same design, using the 19 Nov method with the 19 Nov seed formula (profile index; `cell()` of `run_site_evidence_profiles.py`).

**Nodes for 50x168.** No archived table exists for this design. Build only the grid nodes that bracket the estimates of the simulated sites inside the calibration range. These are exactly the nodes `NITable.plugin` reads, as in experiment E7.8 and the k6 critical margins.
- Each node: 50,000 null replicates at the node's AUROC and correlation, with the candidate at the margin.
- Seed formula `[20261120, n+, n−, ia, ir, 50]`, which is the archived formula with a new root.
- Assertion: every node that is read has been built.

### C2. Parameter sensitivity of the centre profiles
For each PI-CAI centre, evaluate the incumbent AUROC and the correlation at the lower 95% limit, the point estimate and the upper 95% limit. This gives a 3 × 3 grid of 9 profiles, of which 8 are new.

**How the limits are defined:**
- AUROC limits: logit-scale DeLong interval, as in Table 4.
- Correlation limits: Fisher-z interval of the pooled estimate, with standard error 1/√((n+ − 3) + (n− − 3)).
- All limits are rounded to two decimals.
- PCNN's lower AUROC limit (0.37) is truncated at 0.50. An incumbent at or below chance would not be in use, and the requirement is largest near 0.50.

| Centre | n−/n+ | Incumbent AUROC (lower, point, upper) | Correlation (lower, point, upper) |
|---|---|---|---|
| RUMC | 76/32 | 0.58, 0.70, 0.80 | 0.77, 0.84, 0.89 |
| PCNN | 32/15 | 0.50 (0.37 truncated), 0.55, 0.72 | 0.82, 0.90, 0.94 |
| ZGT | 37/11 | 0.63, 0.83, 0.94 | 0.84, 0.91, 0.95 |

**Design and outputs:**
- Events n+ ∈ {15, 20, 30, 40, 60, 80, 120, 160, 240}; n− = round(ratio × n+). No design below the evidence screen is evaluated.
- For each cell:
  - the uncalibrated actual-to-nominal ratio at 0.005 (60,000 null replicates);
  - the oracle-calibrated release probability for Δ = 0 at 0.05/3 and 0.05 (20,000 replicates).
- Events needed for 80% at 0.05/3 and at 0.05: log-linear interpolation as in the 19 Nov run; "> 240" if not reached.
- Seeds: `[20261120, 100 + 10·centre + variant, n+, kind]`.

**Summary.** For each centre, report the range (minimum to maximum over the 9 profiles) of:
- the events needed;
- the uncalibrated ratio at 15 events.

This is a sensitivity range, not a confidence interval for the requirement.

### C3. Extension of the 19 Nov grid
- Add cells at 160 and 240 events for the five 19 Nov profiles, with the 19 Nov seed formula `[20261119, profile, n+, kind]`.
- Every profile's curve can then reach 0.8 inside the plotted range.
- Existing cells are untouched.
- Regression check: the new code must reproduce one 19 Nov cell exactly (RUMC, 15 events).

## Fixed in advance
- One run; no tuning; every cell reported.
- The run stops when all cells are computed.

**Interpretation rules, written before the results:**
- (a) If the full procedure is within 0.03 of the oracle value at every checked design, level and Δ, the planning curves are described as approximating the full procedure "at the three checked designs". Otherwise the largest difference is reported, and the curves are described as an approximation that is optimistic by up to that amount.
- (b) The events needed are always described as conditional planning estimates, never as recommendations.
- (c) Sensitivity ranges are reported as the consequence of a centre's estimation uncertainty, not as uncertainty intervals of a true requirement.

## What each result can support
- C1: the adequacy of the planning approximation at three designs (RUMC 32/76 from 19 Nov, F1 and F2), within the binormal model.
- C2: how strongly planning numbers derived from a small local sample depend on its estimates.

**Not supported:**
- validity or power outside the binormal model, which the main simulation study addresses;
- clinical sample-size recommendations;
- deployment decisions.
