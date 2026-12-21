"""Supplementary S11 (margin -> operating point) and S12 (positives needed to show absolute adequacy).

Deterministic; no data. Usage: python3 -I calc_s11_s12_translation.py [out.json]
"""
import json
import sys

import numpy as np
from scipy.stats import norm


def spec_at_sens(auc, sens=0.90):
    # equal-variance binormal ROC: negatives N(0,1), positives N(mu,1), AUROC = Phi(mu/sqrt2)
    mu = np.sqrt(2) * norm.ppf(auc)
    return float(norm.cdf(mu - norm.ppf(sens)))


def hanley_mcneil_se(auc, n_pos, n_neg):
    q1, q2 = auc / (2 - auc), 2 * auc * auc / (1 + auc)
    return np.sqrt((auc * (1 - auc) + (n_pos - 1) * (q1 - auc * auc) + (n_neg - 1) * (q2 - auc * auc)) / (n_pos * n_neg))


def positives_needed(true_auc, tau, ratio=3, alpha=0.025, power=0.80, null_variance=False):
    za, zb = norm.ppf(1 - alpha), norm.ppf(power)
    for n in range(5, 100000):
        se1 = hanley_mcneil_se(true_auc, n, ratio * n)
        se0 = hanley_mcneil_se(tau, n, ratio * n) if null_variance else se1
        if za * se0 + zb * se1 <= true_auc - tau:
            return n
    return None


def main(out):
    s11 = []
    for a0 in (0.70, 0.75, 0.80, 0.85):
        before, after = spec_at_sens(a0), spec_at_sens(a0 - 0.05)
        s11.append({"incumbent_auc": a0, "spec_incumbent": round(before, 3), "spec_after_loss": round(after, 3),
                    "loss_points": round(100 * (before - after), 1)})
    s12 = []
    for true_auc, tau in ((0.80, 0.70), (0.85, 0.75), (0.75, 0.65), (0.80, 0.75)):
        s12.append({"true_auc": true_auc, "tau": tau,
                    "n_pos_alt_variance": positives_needed(true_auc, tau),
                    "n_pos_null_alt_variance": positives_needed(true_auc, tau, null_variance=True)})
    res = {"S11_sensitivity": 0.90, "S11_margin": 0.05, "S11": s11,
           "S12_alpha_one_sided": 0.025, "S12_power": 0.80, "S12_neg_per_pos": 3, "S12": s12}
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    from sitecal import paths as P
    main(sys.argv[1] if len(sys.argv) > 1 else P.legacy("04_STATISTICAL_METHOD", "results_s11_s12.json"))
