"""E7.11 (protocol PU01-R1-E7 v1.0): missed-cancer translation of a 0.05 AUROC loss; deterministic, no random numbers.

Equal-variance binormal model (negatives N(0,1), positives N(mu,1), mu = sqrt(2)*Phi^-1(AUROC)). The threshold gives 90%
sensitivity for the incumbent; the candidate (AUROC 0.05 lower) is evaluated at the same specificity.
Usage: python3 -I calc_e7_11_translation.py
"""
import os, sys
import numpy as np
from scipy.special import ndtr, ndtri
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e7common as C  # noqa: E402

if __name__ == "__main__":
    rows = []
    for a0 in (0.70, 0.75, 0.80, 0.85):
        mu0, muc = np.sqrt(2) * ndtri(a0), np.sqrt(2) * ndtri(a0 - 0.05)
        c = mu0 - ndtri(0.90)                       # threshold on the latent scale: incumbent sensitivity 0.90
        spec = float(ndtr(c))
        sens_c = float(ndtr(muc - c))
        rows.append({"incumbent_auroc": a0, "candidate_auroc": round(a0 - 0.05, 2), "specificity_fixed": round(spec, 4),
                     "sensitivity_incumbent": 0.90, "sensitivity_candidate": round(sens_c, 4),
                     "additional_missed_per_100_with_outcome": round(100 * (0.90 - sens_c), 2)})
    C.dump(os.path.join(C.out_dir("e7_11_translation"), "e7_11_translation.json"), {"rows": rows})
    for r in rows:
        print(r)
