"""Core statistics: paired DeLong inference (batched, tie-aware),
non-inferiority and absolute-adequacy Wald statistics, and nuisance estimates.

All functions operate on batches: arrays of shape (B, n) hold B independent replicates of one site.
Scores of the candidate (c) and incumbent (0) are paired by patient (same column index).
"""
import numpy as np
from scipy import stats
from scipy.special import ndtr, ndtri

_EPS = 1e-12


def _midranks(a):
    """Midranks along the last axis (ties receive the average rank), shape preserved."""
    return stats.rankdata(a, method="average", axis=-1)


def placement_values(pos, neg):
    """DeLong structural components for one model.

    pos: (B, n_pos) scores of positive cases; neg: (B, n_neg) scores of negative cases.
    Returns (auc, v10, v01) with v10: (B, n_pos), v01: (B, n_neg), using psi(x, y) = 1{x>y} + 0.5*1{x=y}.
    """
    n_pos, n_neg = pos.shape[-1], neg.shape[-1]
    comb = np.concatenate([pos, neg], axis=-1)
    r_all = _midranks(comb)
    r_pos = _midranks(pos)
    r_neg = _midranks(neg)
    v10 = (r_all[..., :n_pos] - r_pos) / n_neg          # share of negatives below each positive (+ half ties)
    v01 = 1.0 - (r_all[..., n_pos:] - r_neg) / n_pos     # share of positives above each negative (+ half ties)
    auc = v10.mean(axis=-1)
    return auc, v10, v01


def _rowcov(a, b):
    n = a.shape[-1]
    if n < 2:
        return np.zeros(a.shape[:-1])
    am = a - a.mean(axis=-1, keepdims=True)
    bm = b - b.mean(axis=-1, keepdims=True)
    return (am * bm).sum(axis=-1) / (n - 1)


def delong_paired(pos_c, neg_c, pos_0, neg_0):
    """Paired DeLong estimates for two models evaluated on the same patients.

    Returns dict with auc_c, auc_0, delta (= auc_c - auc_0), se_delta, se_c, se_0, cov.
    """
    n_pos, n_neg = pos_c.shape[-1], neg_c.shape[-1]
    auc_c, v10c, v01c = placement_values(pos_c, neg_c)
    auc_0, v100, v010 = placement_values(pos_0, neg_0)
    var_c = _rowcov(v10c, v10c) / n_pos + _rowcov(v01c, v01c) / n_neg
    var_0 = _rowcov(v100, v100) / n_pos + _rowcov(v010, v010) / n_neg
    cov = _rowcov(v10c, v100) / n_pos + _rowcov(v01c, v010) / n_neg
    var_d = np.maximum(var_c + var_0 - 2.0 * cov, _EPS)
    return {
        "auc_c": auc_c, "auc_0": auc_0, "delta": auc_c - auc_0,
        "se_delta": np.sqrt(var_d), "se_c": np.sqrt(np.maximum(var_c, 0.0)),
        "se_0": np.sqrt(np.maximum(var_0, 0.0)), "cov": cov,
    }


def ni_pvalue(delta, se_delta, margin):
    """One-sided Wald p-value for H0: Delta <= -margin (normal reference)."""
    z = (delta + margin) / se_delta
    return 1.0 - ndtr(z), z


def ni_pvalue_t(delta, se_delta, margin, df):
    """Student-t reference with df degrees of freedom (heuristic; sensitivity analysis only)."""
    z = (delta + margin) / se_delta
    return stats.t.sf(z, df), z


def abs_pvalue(auc, se, tau):
    """One-sided Wald p-value for H0: AUROC <= tau (absolute adequacy component)."""
    z = (auc - tau) / np.maximum(se, np.sqrt(_EPS))
    return 1.0 - ndtr(z), z


def normal_scores(a):
    """Rank-based normal scores Phi^-1((r - 1/2) / n), r the midrank among the n scores of the last axis
    (invariant to monotone transforms)."""
    n = a.shape[-1]
    return ndtri((_midranks(a) - 0.5) / n)


def within_class_rho(pos_c, neg_c, pos_0, neg_0):
    """Pooled within-class normal-score correlation between candidate and incumbent scores.

    Returns (rho_hat, z_bar, se_z): Fisher-z pooled over the two classes with weights n_class - 3.
    Under a Gaussian copula this estimates the latent within-class correlation.
    """
    out_z, out_w = [], []
    for a, b in ((pos_c, pos_0), (neg_c, neg_0)):
        n = a.shape[-1]
        w = max(n - 3, 0)
        if w == 0:
            continue
        sa, sb = normal_scores(a), normal_scores(b)
        r = _rowcov(sa, sb) / np.sqrt(np.maximum(_rowcov(sa, sa) * _rowcov(sb, sb), _EPS))
        r = np.clip(r, -0.999999, 0.999999)
        out_z.append(np.arctanh(r) * w)
        out_w.append(w)
    W = float(sum(out_w))
    zbar = sum(out_z) / W
    return np.tanh(zbar), zbar, 1.0 / np.sqrt(W)


def auc_logit_interval(auc, se, z):
    """Logit-scale Wald interval for an AUROC (better behaved near 0/1 than the raw scale)."""
    a = np.clip(auc, 1e-6, 1 - 1e-6)
    s = np.maximum(se, 1e-9) / (a * (1 - a))
    lo = 1.0 / (1.0 + np.exp(-(np.log(a / (1 - a)) - z * s)))
    hi = 1.0 / (1.0 + np.exp(-(np.log(a / (1 - a)) + z * s)))
    return lo, hi


def wilson(k, n, z=1.959963984540054):
    """Wilson score interval for a binomial proportion (vectorised)."""
    k = np.asarray(k, dtype=float); n = np.asarray(n, dtype=float)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return np.maximum(0.0, c - h), np.minimum(1.0, c + h)
