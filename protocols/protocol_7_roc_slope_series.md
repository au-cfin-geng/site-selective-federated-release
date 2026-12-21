# Protocol 7: how far from the equal-variance ROC shape does the calibration hold? (exploratory)

Written and committed before the run (22 Nov 2026), final independent review. Script: `04_STATISTICAL_METHOD/k2/run_slope_series.py`.

## Why
The calibration model assumes equal-variance binormal ROC curves (binormal slope b = 1 for both models; b is the ratio of the score standard deviation among patients without the outcome to that among patients with it, on the binormal scale). The archived single-site results (Protocol 1) locate the method's principal failure at this assumption, but only at three points:

| Archived setting | Candidate slope | Incumbent slope | Calibrated test, largest ratio at any Holm level | Cells failing criterion V |
|---|---|---|---|---|
| Binormal model | 1.0 | 1.0 | 1.02 | 0 of 24 |
| Unequal variance | 0.6 | 0.6 | 1.59 | 10 of 24 |
| Unequal variance | 1.5 | 1.5 | 0.94 | 0 of 24 |
| Crossing ROC curves | 0.7 | 1.3 | 2.43 | 11 of 24 |

Two things are therefore unknown, and both decide how the limitation must be worded and what a user should check:
1. **Where between slope 1.0 and 0.6 validity is lost** when both models share the slope. (The manuscript currently describes the boundary as a difference in shape between the two models; in the 0.6 setting the two models have the same shape.)
2. **Whether a difference between the two models' slopes matters by itself, and in which direction.** Only one direction (candidate 0.7, incumbent 1.3) was evaluated.

## Design
Identical to the archived single-site validity experiment (Protocol 1, E2) except for the mechanisms and the seed root:
- Candidate exactly at the margin (delta = 0.05); 60,000 null replicates per cell.
- Designs 15/32, 17/76, 25/75, 50/150; incumbent AUROC 0.62, 0.78, 0.88; latent correlation 0.5, 0.92 (24 cells per mechanism).
- Binormal scores with Gaussian dependence: patients without the outcome N(0, 1); patients with it N(mu, 1/b^2), with mu solved so that the population AUROC is exact (the archived generator, with the slopes passed directly).
- The archived calibration tables, unchanged (built under slope 1), and the unchanged procedure: plug-in with the Monte Carlo upper bound; a site whose estimates fall outside the calibration range is not tested and counts as a non-rejection.
- Levels: Holm levels 0.05/j, j = 1..10.

| New mechanism | Candidate slope | Incumbent slope |
|---|---|---|
| S1 common slope 0.9 | 0.9 | 0.9 |
| S2 common slope 0.8 | 0.8 | 0.8 |
| S3 common slope 0.7 | 0.7 | 0.7 |
| S4 mild difference, candidate lower | 0.85 | 1.15 |
| S5 mild difference, candidate higher | 1.15 | 0.85 |
| S6 reversed crossing | 1.3 | 0.7 |

Seed root 20261122; cell stream `[20261122, mechanism index, design index, AUROC index, correlation index]`. 144 cells, 8.64 million simulated sites. No patient-level data are read. No table, level or rule is changed or tuned.

## Regression check (before interpretation)
With the archived seed, the driver must reproduce the archived counts of three archived cells exactly (17/76: binormal 0.88/0.92; unequal variance 0.6 at 0.78/0.92; crossing at 0.88/0.5). This shows that passing slopes directly gives the archived generator. If any count differs, stop and investigate.

## Quantities (per mechanism)
- Cells failing criterion V, the pre-declared validity criterion of Protocol 1: at some Holm level the actual-to-nominal ratio exceeds 1.2 and the Wilson 95% lower bound of the rejection rate exceeds the level.
- Largest and median calibrated ratio over cells, at any Holm level and at 0.005; the same for the uncalibrated test.
- Implied family-wise error for ten sites all at the margin (Proposition 1), calibrated and nominal Holm.
- Share of sites outside the calibration range.

## Reporting rules (fixed before the run)
- **R1 (common slope).** Report the outcome at every evaluated slope (0.6, 0.7, 0.8, 0.9, 1.0, 1.5; archived and new). The text may say that the calibrated test "met the validity criterion for common slopes of b* or more" only for the smallest b* such that no cell fails at b* or at any larger evaluated slope. If cells fail at 0.9, the text must say that even a slope of 0.9 failed.
- **R2 (difference between the models).** Report failing cells and largest ratios for S4-S6 next to the archived crossing setting. The text may describe the failure as tied to the candidate having the smaller slope only if S5 and S6 have no failing cell; otherwise both directions are reported as failing.
- **R3 (wording of the limitation).** Whatever the outcome, the manuscript must describe the boundary as a departure from the equal-variance shape (which includes two models that share a slope below 1), not only as a difference between the two models.
- **R4 (scope).** All six mechanisms are reported in the Supplement, favourable or not. The series stays within binormal ROC curves with Gaussian dependence at 24 cells per mechanism; it gives no guarantee for other shapes and no new validity claim beyond the evaluated cells. Labelled exploratory: it was designed after the archived results were known.
- **R5 (stopping).** One run. No further mechanism, slope or design is added afterwards unless the regression check fails or the results contradict the archived ones.
