# Protocol: where the paired test's tail error comes from (exploratory)

Written and committed before the run (20 Nov 2026), final writing round. Script: `04_STATISTICAL_METHOD/k2/run_tail_mechanism.py`.

## Question
The uncalibrated paired DeLong non-inferiority test rejects a candidate at the margin about 5.1 times as often as nominal at 0.005 with 17/76 patients, incumbent AUROC 0.88 and correlation 0.92 (E2, 60,000 replicates). The manuscript currently offers only a plausible explanation: the standard error of a difference between two similar models is estimated poorly. The archived Student-t simplification (min(n+, n-) - 1 = 16 degrees of freedom) still gives 3.0 times nominal (S6), so "few degrees of freedom" alone does not explain the size of the excess.

How much of the excess comes from
- the estimated standard error (the denominator), and how much from
- the shape of the estimated difference (the numerator)?

Why does higher correlation, which makes the difference more precise, make the tail worse?

## Design
Binormal calibration model (equal variances, Gaussian copula), candidate exactly at the margin (candidate AUROC = incumbent - 0.05), delta = 0.05. Research code `pu01rev` (`dgp.simulate_site`, `core.delong_paired`, `core.placement_values`).

| Profile | n+/n- | Incumbent AUROC | Correlation | Published uncalibrated ratio at 0.005 (E2) |
|---|---|---|---|---|
| P1 accurate incumbent, close update | 17/76 | 0.88 | 0.92 | 5.14 |
| P2 accurate incumbent, less similar update | 17/76 | 0.88 | 0.50 | 1.96 |
| P3 less accurate incumbent, close update | 17/76 | 0.62 | 0.92 | 1.63 |
| P4 as P1 with more events | 50/150 | 0.88 | 0.92 | 2.50 |

- **Replicates.** 400,000 per profile (stream 0) and an independent 400,000 (stream 1) to estimate the true standard deviation SD* of the estimated difference.
- **Seeds.** `default_rng([20261121, profile index, n+, stream])`; chunks of 4,000.

## Quantities (per profile)
1. **True standard deviation.** SD*: the standard deviation of the estimated difference over stream 1.
2. **Two statistics:**
   - standard statistic T = (difference + 0.05) / estimated SE;
   - oracle statistic T* = (difference + 0.05) / SD*.

   For each, the one-sided actual-to-nominal rejection ratio at 0.05 and 0.005, with Wilson 95% intervals.
3. **The estimated SE relative to SD\*:**
   - mean;
   - coefficient of variation;
   - 5th, 50th and 95th percentiles;
   - effective degrees of freedom of the estimated variance, nu_eff = 2 / CV(variance)^2. This is a descriptive moment match, not a correction.
4. **Among replicates that T rejects at 0.005:**
   - the share with estimated SE below SD*;
   - the median ratio of estimated SE to SD*.
5. **Spearman correlation** between the estimated difference and its estimated SE.
6. **Mean share** of the estimated variance contributed by the patients with the outcome.
7. **Shape of the estimated difference:** skewness and excess kurtosis.

## Regression check (before interpretation)
The standard ratio at 0.005 must agree with the published E2 value within three combined Monte Carlo standard errors. If it does not, stop and investigate before interpreting.

## Interpretation rules (fixed before the run)
- **R1 (source of the excess, P1).**
  - If the oracle ratio at 0.005 is at most 1.5 while the standard ratio is at least 4, the excess is attributed mainly to the estimated standard error.
  - If the oracle ratio is at least 2.5, the shape of the estimated difference is reported as a material contributor.
  - Otherwise both are reported without a single attribution.
- **R2 (correlation paradox, P2 to P1).** The manuscript may say that correlation made the difference more precise but its precision harder to estimate only if both of these hold:
  - SD* is smaller at correlation 0.92;
  - nu_eff is at least 25% (relative) smaller at correlation 0.92.

  Otherwise the numbers are reported without that statement.
- **R3 (scope).**
  - All four profiles are reported in the Supplement, whatever the outcome.
  - The main text gets at most two sentences, labelled exploratory.
  - The method, calibration tables, results and decisions are unchanged.

## Status
Exploratory, post hoc mechanism analysis within the calibration model. It uses no patient-level data and introduces no new test or correction.
