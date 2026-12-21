"""Data-generating mechanisms (DGPs) for paired candidate/incumbent scores at one site.

Every mechanism is specified by a dict `spec`; `make_spec(...)` solves the location parameters so that the
*population* AUROCs equal the targets exactly (closed form or deterministic numerical integration).

Family M0 ("binormal_gauss") is the binormal calibration model of the manuscript: equal-variance binormal ROC curves and a
Gaussian copula with one within-class correlation. It is the *calibration family* of the method.
All other mechanisms are used only for independent evaluation.
"""
import numpy as np
from scipy import integrate, optimize, stats
from scipy.special import ndtr, ndtri

FLOOR = -50.0  # floor score used by the 'floor_mass' tie mechanism (below any continuous score)


# ----------------------------------------------------------------------------- latent copula draws
def _latent_pair(rng, shape, rho, copula, df=4):
    """Return (z_c, z_0), each marginally N(0,1), jointly following the requested copula."""
    if copula == "gauss":
        g1 = rng.standard_normal(shape)
        g2 = rho * g1 + np.sqrt(1.0 - rho * rho) * rng.standard_normal(shape)
        return g1, g2
    if copula == "t":
        g1 = rng.standard_normal(shape)
        g2 = rho * g1 + np.sqrt(1.0 - rho * rho) * rng.standard_normal(shape)
        w = np.sqrt(rng.chisquare(df, size=shape) / df)
        u1, u2 = stats.t.cdf(g1 / w, df), stats.t.cdf(g2 / w, df)
        return ndtri(np.clip(u1, 1e-12, 1 - 1e-12)), ndtri(np.clip(u2, 1e-12, 1 - 1e-12))
    if copula in ("clayton", "clayton_survival"):
        tau = 2.0 / np.pi * np.arcsin(rho)           # match Kendall's tau of the Gaussian copula
        theta = 2.0 * tau / (1.0 - tau)
        v = rng.gamma(1.0 / theta, 1.0, size=shape)
        e1, e2 = rng.exponential(size=shape), rng.exponential(size=shape)
        u1 = (1.0 + e1 / v) ** (-1.0 / theta)
        u2 = (1.0 + e2 / v) ** (-1.0 / theta)
        if copula == "clayton_survival":               # upper-tail dependence instead of lower-tail
            u1, u2 = 1.0 - u1, 1.0 - u2
        return ndtri(np.clip(u1, 1e-12, 1 - 1e-12)), ndtri(np.clip(u2, 1e-12, 1 - 1e-12))
    raise ValueError(copula)


# ----------------------------------------------------------------------------- per-model marginal maps
def _apply_margin(z, cls, m):
    """Map a latent N(0,1) draw to a score for model parameters m and class cls ('pos'/'neg')."""
    kind = m["kind"]
    if kind == "binormal":          # negatives N(0,1); positives N(mu, sigma^2)
        return z if cls == "neg" else m["mu"] + m["sigma"] * z
    if kind == "bi_t":              # class-conditional t_df, location shift mu for positives
        t = stats.t.ppf(ndtr(z), m["df"])
        return t if cls == "neg" else m["mu"] + t
    raise ValueError(kind)


def simulate_site(rng, B, n_pos, n_neg, spec):
    """Draw B replicates of one site: returns pos_c, neg_c, pos_0, neg_0 with shapes (B, n)."""
    if spec["family"] == "plasmode":
        return _simulate_plasmode(rng, B, n_pos, n_neg, spec)
    out = {}
    for cls, n, rho in (("pos", n_pos, spec["rho_pos"]), ("neg", n_neg, spec["rho_neg"])):
        zc, z0 = _latent_pair(rng, (B, n), rho, spec["copula"], spec.get("df", 4))
        if cls == "pos" and spec.get("mixture") is not None:
            # positives belong to a 'subtle' (prob pi) or 'obvious' component shared by both models
            mix = spec["mixture"]
            comp = rng.random((B, n)) < mix["pi"]
            sc = np.where(comp, mix["mu_c"][0], mix["mu_c"][1]) + zc
            s0 = np.where(comp, mix["mu_0"][0], mix["mu_0"][1]) + z0
        else:
            sc, s0 = _apply_margin(zc, cls, spec["m_c"]), _apply_margin(z0, cls, spec["m_0"])
        out[cls] = [sc, s0]
    pos_c, pos_0 = out["pos"]
    neg_c, neg_0 = out["neg"]
    ties = spec.get("ties")
    if ties is not None and ties[0] == "round":
        L = ties[1]
        rd = lambda s: np.round(L * ndtr(s)) / L            # bounded [0,1] scores with L+1 levels
        pos_c, neg_c, pos_0, neg_0 = rd(pos_c), rd(neg_c), rd(pos_0), rd(neg_0)
    elif ties is not None and ties[0] == "floor_mass":
        q = ties[1]
        floor = rng.random(neg_c.shape) < q                  # the same 'obviously negative' patients for both models
        neg_c = np.where(floor, FLOOR, neg_c)
        neg_0 = np.where(floor, FLOOR, neg_0)
    if spec.get("monotone_transform"):                       # null perturbation (rank invariance check)
        f = lambda s: 1.0 / (1.0 + np.exp(-s))
        pos_c, neg_c, pos_0, neg_0 = f(pos_c), f(neg_c), f(pos_0), f(neg_0)
    return pos_c, neg_c, pos_0, neg_0


# ----------------------------------------------------------------------------- population AUROCs
def _auc_binormal(mu, sigma):
    return ndtr(mu / np.sqrt(1.0 + sigma * sigma))


def _auc_bi_t(mu, df):
    f = lambda x: stats.t.cdf(x + mu, df) * stats.t.pdf(x, df)
    return integrate.quad(f, -np.inf, np.inf, limit=200)[0]


def _auc_round(m, L):
    """Exact AUROC (with half-credit ties) of a binormal model after rounding L*Phi(s) to integers."""
    k = np.arange(L + 1)
    edges = np.concatenate([[-np.inf], ndtri(np.clip((k[:-1] + 0.5) / L, 1e-15, 1 - 1e-15)), [np.inf]])

    def probs(loc, scale):
        c = ndtr((edges - loc) / scale)
        return np.diff(c)

    pn = probs(0.0, 1.0)
    pp = probs(m["mu"], m["sigma"])
    Fn = np.concatenate([[0.0], np.cumsum(pn)[:-1]])
    return float(np.sum(pp * (Fn + 0.5 * pn)))


def _mu_for_auc(target, sigma=1.0, kind="binormal", df=4, ties=None):
    if kind == "binormal" and ties is None:
        return ndtri(target) * np.sqrt(1.0 + sigma * sigma)
    if kind == "binormal" and ties[0] == "round":
        g = lambda mu: _auc_round({"mu": mu, "sigma": sigma}, ties[1]) - target
    elif kind == "bi_t":
        g = lambda mu: _auc_bi_t(mu, df) - target
    else:
        raise ValueError(kind)
    return optimize.brentq(g, -6.0, 8.0, xtol=1e-10)


def make_spec(name, auc_0, delta, rho, **kw):
    """Build a named mechanism with population AUROCs (auc_0 + delta, auc_0) and latent correlation rho."""
    auc_c = auc_0 + delta
    spec = {"name": name, "auc_c": auc_c, "auc_0": auc_0, "delta": delta, "rho": rho,
            "family": "copula", "copula": "gauss", "rho_pos": rho, "rho_neg": rho, "ties": None,
            "mixture": None, "monotone_transform": False}
    b_c = b_0 = 1.0
    kind = "binormal"
    if name == "binormal_gauss":                               # M0: calibration family
        pass
    elif name == "monotone_logistic":                          # M0 seen through a monotone map (must be identical)
        spec["monotone_transform"] = True
    elif name == "uneq_var_b0.6":
        b_c = b_0 = 0.6
    elif name == "uneq_var_b1.5":
        b_c = b_0 = 1.5
    elif name == "crossing_roc":
        b_c, b_0 = 0.7, 1.3
    elif name == "class_rho_pos_low":
        spec["rho_pos"], spec["rho_neg"] = max(rho - 0.4, 0.0), rho
    elif name == "class_rho_neg_low":
        spec["rho_pos"], spec["rho_neg"] = rho, max(rho - 0.4, 0.0)
    elif name == "t3_copula":
        spec["copula"], spec["df"] = "t", 3
    elif name == "clayton":
        spec["copula"] = "clayton"
    elif name == "clayton_survival":
        spec["copula"] = "clayton_survival"
    elif name == "ties_round20":
        spec["ties"] = ("round", 20)
    elif name == "floor_mass0.4":
        spec["ties"] = ("floor_mass", 0.4)
    elif name == "mixture_casemix":
        spec["mixture"] = "pending"
    elif name == "bi_t3":
        kind = "bi_t"
    else:
        raise ValueError(name)

    if spec["mixture"] == "pending":
        # positives: 50% subtle and 50% obvious cases; the candidate is relatively better on subtle cases.
        pi = 0.5
        m0 = optimize.brentq(lambda d: pi * ndtr((d) / np.sqrt(2)) + (1 - pi) * ndtr((d + 1.5) / np.sqrt(2)) - auc_0, -6, 6)
        mu_0 = (m0, m0 + 1.5)
        mc = optimize.brentq(lambda d: pi * ndtr((d) / np.sqrt(2)) + (1 - pi) * ndtr((d + 0.6) / np.sqrt(2)) - auc_c, -6, 6)
        mu_c = (mc, mc + 0.6)
        spec["mixture"] = {"pi": pi, "mu_0": mu_0, "mu_c": mu_c}
        spec["m_c"] = spec["m_0"] = {"kind": "binormal", "mu": 0.0, "sigma": 1.0}  # negatives N(0,1)
        return spec

    ties = spec["ties"]
    if ties is not None and ties[0] == "floor_mass":
        q = ties[1]                                      # AUROC = (1-q)*AUROC_cont + q for each model
        a_c_cont = (auc_c - q) / (1 - q)
        a_0_cont = (auc_0 - q) / (1 - q)
        if not (0.5 < a_0_cont < 0.999 and 0.0 < a_c_cont < 0.999):
            raise ValueError("floor_mass target outside feasible range")
        spec["m_c"] = {"kind": "binormal", "mu": _mu_for_auc(a_c_cont), "sigma": 1.0}
        spec["m_0"] = {"kind": "binormal", "mu": _mu_for_auc(a_0_cont), "sigma": 1.0}
        return spec
    if kind == "bi_t":
        spec["m_c"] = {"kind": "bi_t", "mu": _mu_for_auc(auc_c, kind="bi_t", df=3), "df": 3}
        spec["m_0"] = {"kind": "bi_t", "mu": _mu_for_auc(auc_0, kind="bi_t", df=3), "df": 3}
        return spec
    s_c, s_0 = 1.0 / b_c, 1.0 / b_0
    spec["m_c"] = {"kind": "binormal", "mu": _mu_for_auc(auc_c, s_c, ties=ties), "sigma": s_c}
    spec["m_0"] = {"kind": "binormal", "mu": _mu_for_auc(auc_0, s_0, ties=ties), "sigma": s_0}
    return spec


def population_auc(m, ties=None):
    """Population AUROC implied by model parameters (used in unit tests)."""
    if ties is not None and ties[0] == "round":
        return _auc_round(m, ties[1])
    if m["kind"] == "bi_t":
        return _auc_bi_t(m["mu"], m["df"])
    return float(_auc_binormal(m["mu"], m["sigma"]))


# ----------------------------------------------------------------------------- empirical plasmode
def make_plasmode_spec(score_c, score_0, y, delta, rho_note="empirical"):
    """Empirical population from real paired scores; the candidate is degraded to the NI boundary.

    Candidate scores are probit-ranked (g = Phi^-1(rank/(n+1)), computed on the whole population) and receive
    independent N(0, sigma^2) noise per draw; sigma is solved so that the population AUROC difference equals
    `delta` exactly (pairwise formula Phi((g_i - g_j)/(sigma*sqrt(2)))).
    """
    y = np.asarray(y).astype(bool)
    n = len(y)
    g = ndtri(stats.rankdata(score_c) / (n + 1.0))
    gp, gn = g[y], g[~y]
    s0p, s0n = np.asarray(score_0)[y], np.asarray(score_0)[~y]
    diff0 = s0p[:, None] - s0n[None, :]
    auc_0 = float(np.mean((diff0 > 0) + 0.5 * (diff0 == 0)))
    dg = gp[:, None] - gn[None, :]
    target = auc_0 + delta
    f = lambda sig: float(np.mean(ndtr(dg / (sig * np.sqrt(2.0))))) - target
    sigma = optimize.brentq(f, 1e-4, 50.0, xtol=1e-10)
    return {"name": "plasmode", "family": "plasmode", "gp": gp, "gn": gn, "s0p": s0p, "s0n": s0n,
            "sigma": sigma, "auc_0": auc_0, "auc_c": target, "delta": delta, "rho": rho_note}


def _simulate_plasmode(rng, B, n_pos, n_neg, spec):
    ip = rng.integers(0, len(spec["gp"]), size=(B, n_pos))
    ineg = rng.integers(0, len(spec["gn"]), size=(B, n_neg))
    pos_c = spec["gp"][ip] + spec["sigma"] * rng.standard_normal((B, n_pos))
    neg_c = spec["gn"][ineg] + spec["sigma"] * rng.standard_normal((B, n_neg))
    return pos_c, neg_c, spec["s0p"][ip], spec["s0n"][ineg]
