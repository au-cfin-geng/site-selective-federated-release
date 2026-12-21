"""Independent re-computation of the paper's headline tail error (final independent review, 22 Nov 2026).

Deliberately shares no code with the project library (04_STATISTICAL_METHOD/sitecal): the paired DeLong
statistic is computed from explicit pairwise comparisons (not from ranks), and the binormal model is drawn
in the manuscript's own parameterisation S = (2y-1) mu(A)/2 + Z.

Checks, at 17 patients with and 76 without the outcome, incumbent AUROC 0.88, correlation 0.92, margin 0.05,
candidate exactly at the margin (AUROC 0.83):
  * actual-to-nominal rejection rate of the uncalibrated test at 0.05 and 0.005 (paper: 1.8 and 5.1);
  * the same at correlation 0.5 (paper: 2.0 at 0.005) and at incumbent AUROC 0.62 (paper: 1.4-1.6);
  * the "true" calibrated value F(0.018) for RUMC-like conditions is NOT recomputed here (needs the tables).
Seed 2026112201 (new stream). Output: independent_headline_check.json
"""
import json, sys, time
import numpy as np
from scipy.stats import norm

def delong_pairwise(pc, nc, p0, n0):
    """pc,p0: (B,n1) positives; nc,n0: (B,n0) negatives. Explicit psi matrices."""
    def comp(pos, neg):
        psi = (pos[:, :, None] > neg[:, None, :]).astype(float) + 0.5 * (pos[:, :, None] == neg[:, None, :])
        return psi.mean(axis=(1, 2)), psi.mean(axis=2), psi.mean(axis=1)   # auc, V10 (B,n1), V01 (B,n0)
    ac, v10c, v01c = comp(pc, nc)
    a0, v100, v010 = comp(p0, n0)
    n1, n2 = pc.shape[1], nc.shape[1]
    d10 = v10c - v100; d01 = v01c - v010          # variance of the difference from the differences of components
    var = d10.var(axis=1, ddof=1) / n1 + d01.var(axis=1, ddof=1) / n2
    return ac - a0, np.sqrt(var)

def run(n1, n2, a0, rho, delta, M, rng, chunk=20000):
    mu0 = np.sqrt(2) * norm.ppf(a0); muc = np.sqrt(2) * norm.ppf(a0 - delta)
    L = np.linalg.cholesky(np.array([[1, rho], [rho, 1.0]]))
    levels = [0.05, 0.025, 0.005]
    cnt = np.zeros(3); done = 0
    while done < M:
        b = min(chunk, M - done)
        zp = rng.standard_normal((b, n1, 2)) @ L.T
        zn = rng.standard_normal((b, n2, 2)) @ L.T
        pc, p0 = muc / 2 + zp[..., 0], mu0 / 2 + zp[..., 1]
        nc, n0 = -muc / 2 + zn[..., 0], -mu0 / 2 + zn[..., 1]
        d, se = delong_pairwise(pc, nc, p0, n0)
        p = norm.sf((d + delta) / se)
        cnt += [(p <= l).sum() for l in levels]
        done += b
    return {f"ratio_{l}": float(c / M / l) for l, c in zip(levels, cnt)} | {
        f"mcse_{l}": float(np.sqrt(c / M * (1 - c / M) / M) / l) for l, c in zip(levels, cnt)}

if __name__ == "__main__":
    rng = np.random.default_rng(2026112201)
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 400000
    out = {}
    t0 = time.time()
    for name, (n1, n2, a0, rho) in {"17/76, A0 0.88, rho 0.92": (17, 76, 0.88, 0.92), "17/76, A0 0.88, rho 0.50": (17, 76, 0.88, 0.50),
                                     "17/76, A0 0.62, rho 0.92": (17, 76, 0.62, 0.92), "15/32, A0 0.88, rho 0.92": (15, 32, 0.88, 0.92),
                                     "50/150, A0 0.88, rho 0.92": (50, 150, 0.88, 0.92)}.items():
        out[name] = run(n1, n2, a0, rho, 0.05, M, rng)
        print(name, {k: round(v, 3) for k, v in out[name].items()}, f"{time.time()-t0:.0f}s", flush=True)
    json.dump({"M": M, "seed": 2026112201, "results": out}, open(__import__("sitecal.paths", fromlist=["legacy"]).legacy("19_FINAL_INDEPENDENT_REVIEW", "independent_checks", "independent_headline_check.json"), "w"), indent=1)
