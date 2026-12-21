"""Nuisance-calibrated p-values for the paired-AUROC non-inferiority test (and the absolute-adequacy test).

For a site design d = (n_pos, n_neg) and nuisance eta = (A0, rho) in the calibration family M0, let
    F_{d,eta}(u) = P_{eta, Delta = -delta}( p_raw <= u )
be the null distribution function of the raw DeLong-Wald p-value at the non-inferiority boundary.
The calibrated p-value is
    p_BB = min{1, sup_{eta in C_beta(data) ∩ E} F^+_{d,eta}(p_raw) + beta}        (Berger & Boos 1994)
where C_beta is a (1-beta) confidence box for eta computed from the site's own data, E is a prespecified
nuisance envelope, and F^+ is a Monte Carlo upper confidence bound evaluated at the next tabulated u >= p_raw.
"""
import json
import os
import numpy as np
from scipy import stats
from scipy.special import ndtr, ndtri

from . import core, dgp

GRID_A = np.round(np.arange(0.35, 0.951, 0.05), 2)                       # incumbent AUROC
GRID_R = np.array([-0.2, 0.0, 0.2, 0.4, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 0.97, 0.99])  # latent within-class correlation
U_GRID = np.exp(np.linspace(np.log(1e-5), np.log(0.5), 400))              # tabulated p-value levels
BETA = 0.001                                                              # Berger-Boos nuisance error budget
GAMMA = 0.01                                                              # Monte Carlo upper-bound error
Z_BOX = float(ndtri(1.0 - BETA / 4.0))                                    # two marginal (1 - beta/2) intervals
ENVELOPE = {"A": (0.35, 0.95), "R": (-0.2, 0.99)}


def design_key(n_pos, n_neg):
    """Calibration family M0 is symmetric in the two classes, so (a, b) and (b, a) share one table."""
    a, b = sorted((int(n_pos), int(n_neg)))
    return f"{a}x{b}"


# ----------------------------------------------------------------------------- table construction
def null_pvalues(rng, n_pos, n_neg, a0, rho, margin, M, chunk=4000):
    spec = dgp.make_spec("binormal_gauss", a0, -margin, rho)
    out = np.empty(M)
    done = 0
    while done < M:
        b = min(chunk, M - done)
        pc, nc, p0, n0 = dgp.simulate_site(rng, b, n_pos, n_neg, spec)
        r = core.delong_paired(pc, nc, p0, n0)
        out[done:done + b] = core.ni_pvalue(r["delta"], r["se_delta"], margin)[0]
        done += b
    return out


def build_ni_table(n_pos, n_neg, margin, M, seed, out_path, grid_a=GRID_A, grid_r=GRID_R):
    counts = np.zeros((len(grid_a), len(grid_r), len(U_GRID)), dtype=np.int64)
    for ia, a0 in enumerate(grid_a):
        for ir, rho in enumerate(grid_r):
            rng = np.random.default_rng([seed, int(n_pos), int(n_neg), ia, ir, int(round(margin * 1000))])
            p = np.sort(null_pvalues(rng, n_pos, n_neg, float(a0), float(rho), margin, M))
            counts[ia, ir] = np.searchsorted(p, U_GRID, side="right")
    np.savez_compressed(out_path, counts=counts, M=M, grid_a=grid_a, grid_r=grid_r, u_grid=U_GRID,
                        n_pos=n_pos, n_neg=n_neg, margin=margin, seed=seed)
    return counts


def null_abs_pvalues(rng, n_pos, n_neg, tau, M, chunk=4000):
    spec = dgp.make_spec("binormal_gauss", tau, 0.0, 0.0)   # candidate AUROC exactly tau
    out = np.empty(M)
    done = 0
    while done < M:
        b = min(chunk, M - done)
        pc, nc, _, _ = dgp.simulate_site(rng, b, n_pos, n_neg, spec)
        auc, v10, v01 = core.placement_values(pc, nc)
        se = np.sqrt(np.maximum(core._rowcov(v10, v10) / n_pos + core._rowcov(v01, v01) / n_neg, 0.0))
        out[done:done + b] = core.abs_pvalue(auc, se, tau)[0]
        done += b
    return out


def build_abs_table(n_pos, n_neg, taus, M, seed, out_path):
    counts = np.zeros((len(taus), len(U_GRID)), dtype=np.int64)
    for it, tau in enumerate(taus):
        rng = np.random.default_rng([seed, int(n_pos), int(n_neg), it, 77])
        p = np.sort(null_abs_pvalues(rng, n_pos, n_neg, float(tau), M))
        counts[it] = np.searchsorted(p, U_GRID, side="right")
    np.savez_compressed(out_path, counts=counts, M=M, taus=np.asarray(taus), u_grid=U_GRID,
                        n_pos=n_pos, n_neg=n_neg, seed=seed)
    return counts


# ----------------------------------------------------------------------------- table use
def _cp_upper(k, M, gamma=GAMMA):
    k = np.asarray(k)
    up = stats.beta.ppf(1.0 - gamma, k + 1, M - k)
    return np.where(k >= M, 1.0, up)


class NITable:
    def __init__(self, path):
        z = np.load(path)
        self.counts = z["counts"]; self.M = int(z["M"])
        self.grid_a = z["grid_a"]; self.grid_r = z["grid_r"]; self.u = z["u_grid"]
        self.Fhat = self.counts / self.M
        self.Fup = _cp_upper(self.counts, self.M)

    def _uindex(self, p):
        """Index of the smallest tabulated u >= p (conservative step evaluation)."""
        return np.clip(np.searchsorted(self.u, p, side="left"), 0, len(self.u) - 1)

    def calibrated(self, p_raw, a_lo, a_hi, r_lo, r_hi, add_beta=True):
        """sup over grid points bracketing the box [a_lo,a_hi] x [r_lo,r_hi] of F^+(p_raw) (+ beta)."""
        p_raw = np.atleast_1d(p_raw)
        iu = self._uindex(p_raw)
        ga, gr = self.grid_a, self.grid_r
        ia_lo = np.clip(np.searchsorted(ga, a_lo, side="right") - 1, 0, len(ga) - 1)
        ia_hi = np.clip(np.searchsorted(ga, a_hi, side="left"), 0, len(ga) - 1)
        ir_lo = np.clip(np.searchsorted(gr, r_lo, side="right") - 1, 0, len(gr) - 1)
        ir_hi = np.clip(np.searchsorted(gr, r_hi, side="left"), 0, len(gr) - 1)
        F = self.Fup[:, :, iu]                                  # (nA, nR, B)
        A = np.arange(len(ga))[:, None, None]
        R = np.arange(len(gr))[None, :, None]
        mask = (A >= ia_lo) & (A <= ia_hi) & (R >= ir_lo) & (R <= ir_hi)
        val = np.where(mask, F, -np.inf).max(axis=(0, 1))
        val = np.where(p_raw > self.u[-1], 1.0, val)
        return np.minimum(1.0, val + (BETA if add_beta else 0.0))

    def envelope(self, p_raw):
        return self.calibrated(p_raw, ENVELOPE["A"][0], ENVELOPE["A"][1], ENVELOPE["R"][0], ENVELOPE["R"][1],
                               add_beta=False)

    def plugin(self, p_raw, a_hat, r_hat, upper=True):
        """Plug-in (parametric-bootstrap) calibration at the estimated nuisance: bilinear interpolation in
        (A0, rho) of the tabulated null CDF, evaluated at the next tabulated u >= p_raw. With upper=True the
        Monte Carlo Clopper-Pearson upper bound F^+ is used (primary method); upper=False uses F-hat."""
        p_raw = np.atleast_1d(p_raw)
        iu = self._uindex(p_raw)
        ga, gr = self.grid_a, self.grid_r
        a = np.clip(a_hat, ga[0], ga[-1]); r = np.clip(r_hat, gr[0], gr[-1])
        i = np.clip(np.searchsorted(ga, a, side="right") - 1, 0, len(ga) - 2)
        j = np.clip(np.searchsorted(gr, r, side="right") - 1, 0, len(gr) - 2)
        ta = (a - ga[i]) / (ga[i + 1] - ga[i]); tr = (r - gr[j]) / (gr[j + 1] - gr[j])
        F = self.Fup if upper else self.Fhat
        f = ((1 - ta) * (1 - tr) * F[i, j, iu] + ta * (1 - tr) * F[i + 1, j, iu]
             + (1 - ta) * tr * F[i, j + 1, iu] + ta * tr * F[i + 1, j + 1, iu])
        return np.where(p_raw > self.u[-1], 1.0, np.minimum(1.0, f))


class AbsTable:
    def __init__(self, path):
        z = np.load(path)
        self.counts = z["counts"]; self.M = int(z["M"]); self.taus = z["taus"]; self.u = z["u_grid"]
        self.Fup = _cp_upper(self.counts, self.M)

    def calibrated(self, p_raw, tau):
        it = int(np.argmin(np.abs(self.taus - tau)))
        if abs(self.taus[it] - tau) > 1e-9:
            raise KeyError(f"tau {tau} not tabulated")
        p_raw = np.atleast_1d(p_raw)
        iu = np.clip(np.searchsorted(self.u, p_raw, side="left"), 0, len(self.u) - 1)
        val = self.Fup[it, iu]
        return np.where(p_raw > self.u[-1], 1.0, np.minimum(1.0, val))


# ----------------------------------------------------------------------------- nuisance confidence box
def nuisance_box(r, rho_hat, rho_zbar, rho_se, z=Z_BOX):
    """(1 - beta) confidence box for (A0, rho): logit-Wald interval for A0, Fisher-z interval for rho."""
    a_lo, a_hi = core.auc_logit_interval(r["auc_0"], r["se_0"], z)
    r_lo, r_hi = np.tanh(rho_zbar - z * rho_se), np.tanh(rho_zbar + z * rho_se)
    return a_lo, a_hi, r_lo, r_hi


def inside_envelope(a_hat, r_hat):
    return ((a_hat >= ENVELOPE["A"][0]) & (a_hat <= ENVELOPE["A"][1])
            & (r_hat >= ENVELOPE["R"][0]) & (r_hat <= ENVELOPE["R"][1]))


class TableStore:
    """Lazy loader for calibration tables in a directory (one npz per design and margin)."""

    def __init__(self, root):
        self.root = root
        self._ni, self._abs = {}, {}

    def ni(self, n_pos, n_neg, margin=0.05):
        key = (design_key(n_pos, n_neg), round(margin, 4))
        if key not in self._ni:
            path = os.path.join(self.root, f"ni_{key[0]}_d{int(round(margin * 1000)):03d}.npz")
            self._ni[key] = NITable(path)
        return self._ni[key]

    def abs(self, n_pos, n_neg):
        key = design_key(n_pos, n_neg)
        if key not in self._abs:
            self._abs[key] = AbsTable(os.path.join(self.root, f"abs_{key}.npz"))
        return self._abs[key]
