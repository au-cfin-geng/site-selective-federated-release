"""Release policies and decision-quality metrics.

A *federation* is a list of K sites, each with a design (n_pos, n_neg) and (in simulation) a truth
(auc_0, delta, rho, mechanism). For every Monte Carlo trial all policies are applied to the same draws.
"""
import numpy as np
from scipy.special import ndtr

from . import calib, core, dgp

MIN_MINORITY = 15      # original evidence screen, generalised to the minority class
MAX_RATIO = 6.0


def screen(n_pos, n_neg):
    """Structural evidence screen (identical for every site-level policy)."""
    if min(n_pos, n_neg) == 0:
        return "R_N"                                   # AUROC cannot be computed
    if min(n_pos, n_neg) >= MIN_MINORITY and max(n_pos, n_neg) / min(n_pos, n_neg) <= MAX_RATIO:
        return "ELIGIBLE"
    return "R_U"                                       # too few cases in the smaller class


def holm(p, alpha, valid):
    """Holm step-down over the columns flagged `valid` (shape (B, K)); returns rejection mask."""
    B, K = p.shape
    pp = np.where(valid, p, np.inf)
    m = valid.sum(axis=1, keepdims=True)
    order = np.argsort(pp, axis=1)
    ps = np.take_along_axis(pp, order, axis=1)
    j = np.arange(K)[None, :]
    thr = alpha / np.maximum(m - j, 1)
    ok = (ps <= thr) & (j < m)
    ok = np.cumprod(ok, axis=1).astype(bool)          # stop at the first non-rejection
    rej = np.zeros_like(ok)
    np.put_along_axis(rej, order, ok, axis=1)
    return rej


def site_statistics(draws, margin, store, taus=(0.70,)):
    """Per-site statistics for one trial batch: draws = list of (pos_c, neg_c, pos_0, neg_0) per site."""
    out = []
    for (pc, nc, p0, n0) in draws:
        n_pos, n_neg = pc.shape[1], nc.shape[1]
        r = core.delong_paired(pc, nc, p0, n0)
        p_raw, z = core.ni_pvalue(r["delta"], r["se_delta"], margin)
        p_t = core.ni_pvalue_t(r["delta"], r["se_delta"], margin, df=min(n_pos, n_neg) - 1)[0]
        rho_hat, zbar, se_z = core.within_class_rho(pc, nc, p0, n0)
        a_lo, a_hi, r_lo, r_hi = calib.nuisance_box(r, rho_hat, zbar, se_z)
        tab = store.ni(n_pos, n_neg, margin)
        inside = calib.inside_envelope(r["auc_0"], rho_hat)
        p_bb = tab.calibrated(p_raw, a_lo, a_hi, r_lo, r_hi)
        p_env = tab.envelope(p_raw)
        p_cal = tab.plugin(p_raw, r["auc_0"], rho_hat, upper=True)     # primary: plug-in with MC upper bound
        p_plug = tab.plugin(p_raw, r["auc_0"], rho_hat, upper=False)   # sensitivity: plug-in with F-hat
        ucb = r["delta"] + 1.959963984540054 * r["se_delta"]
        rec = {"p_raw": p_raw, "p_t": p_t, "p_cal": p_cal, "p_bb": p_bb, "p_env": p_env, "p_plug": p_plug,
               "inside": inside, "degrade_flag": ucb < -margin, "auc_c": r["auc_c"], "auc_0": r["auc_0"],
               "se_c": r["se_c"], "delta": r["delta"], "se_delta": r["se_delta"], "rho_hat": rho_hat}
        abs_tab = store.abs(n_pos, n_neg) if taus else None
        for tau in taus:
            pa = core.abs_pvalue(r["auc_c"], r["se_c"], tau)[0]
            rec[f"p_abs_raw_{tau}"] = pa
            rec[f"p_abs_cal_{tau}"] = abs_tab.calibrated(pa, tau)
        out.append(rec)
    return out


def apply_policies(stats_list, elig, alpha=0.05, alpha_eff=0.025, tau=0.70, pooled_p=None):
    """Return dict policy -> release mask (B, K) for one trial batch. `elig`: list of screen labels per site."""
    K = len(stats_list)
    B = len(stats_list[0]["p_raw"]) if K else 0
    E = np.array([e == "ELIGIBLE" for e in elig])[None, :].repeat(B, axis=0)
    get = lambda key: np.column_stack([s[key] for s in stats_list])
    p_raw, p_t, p_bb, p_env, p_plug = get("p_raw"), get("p_t"), get("p_bb"), get("p_env"), get("p_plug")
    p_cal = get("p_cal")
    inside = get("inside").astype(bool)
    Ev = E & inside                                    # calibrated policies also require the envelope check
    all_elig = E.all(axis=1)
    m = E.sum(axis=1, keepdims=True)
    mv = Ev.sum(axis=1, keepdims=True)
    pol = {}
    pol["P0a_allsites_matched"] = np.where(all_elig[:, None] & (np.where(E, p_raw, 1) <= alpha_eff).all(axis=1)[:, None], True, False) & np.ones((B, K), bool)
    pol["P0b_allsites_own"] = np.where(all_elig[:, None] & (np.where(E, p_raw, 1) <= alpha).all(axis=1)[:, None], True, False) & np.ones((B, K), bool)
    allv = Ev.all(axis=1)
    pol["P0c_allsites_cal"] = np.where(allv[:, None] & (np.where(Ev, p_cal, 1) <= alpha).all(axis=1)[:, None], True, False) & np.ones((B, K), bool)
    pol["P1_local"] = E & (p_raw <= alpha)
    pol["P1c_local_cal"] = Ev & (p_cal <= alpha)
    pol["P2_bonf"] = E & (p_raw <= alpha / np.maximum(m, 1))
    pol["P2c_bonf_cal"] = Ev & (p_cal <= alpha / np.maximum(mv, 1))
    pol["P3_holm"] = holm(p_raw, alpha, E)
    pol["P4_holm_025"] = holm(p_raw, alpha_eff, E)
    pol["P5_cal_holm"] = holm(p_cal, alpha, Ev)            # primary revised method
    pol["P5s_bb_holm"] = holm(p_bb, alpha, Ev)             # strict variant (Berger-Boos)
    pol["P5p_plugin_hat"] = holm(p_plug, alpha, Ev)        # plug-in without the Monte Carlo upper bound
    pol["P5e_envelope"] = holm(p_env, alpha, E)            # worst case over the whole envelope
    pol["P5t_t_ref"] = holm(p_t, alpha, E)                 # Student-t heuristic (sensitivity analysis)
    if f"p_abs_cal_{tau}" in stats_list[0]:
        pj = np.maximum(p_cal, get(f"p_abs_cal_{tau}"))
        pol["P6_cal_holm_abs"] = holm(pj, alpha, Ev)       # joint NI + absolute adequacy (IUT)
    if pooled_p is not None:
        pol["PG_pooled"] = (pooled_p <= alpha)[:, None] & np.ones((B, K), bool)
    return pol


def pooled_pvalue(draws, margin):
    """Pooled federation-wide NI test (all estimable sites' patients pooled into one paired sample)."""
    pcs = [d[0] for d in draws if d[0].shape[1] > 0 and d[1].shape[1] > 0]
    ncs = [d[1] for d in draws if d[0].shape[1] > 0 and d[1].shape[1] > 0]
    p0s = [d[2] for d in draws if d[0].shape[1] > 0 and d[1].shape[1] > 0]
    n0s = [d[3] for d in draws if d[0].shape[1] > 0 and d[1].shape[1] > 0]
    r = core.delong_paired(np.hstack(pcs), np.hstack(ncs), np.hstack(p0s), np.hstack(n0s))
    return core.ni_pvalue(r["delta"], r["se_delta"], margin)[0]


def metrics(rel, delta, margin, auc_c=None, tau=None):
    """Decision-quality metrics for one policy. rel: (B, K) bool; delta: (K,) true AUROC differences."""
    delta = np.asarray(delta, float)
    U = delta <= -margin + 1e-12                       # unacceptably inferior (true null)
    Bn = delta > 1e-12                                 # beneficial (strict improvement)
    N = ~U & ~Bn                                       # non-inferior but not beneficial
    K = len(delta)
    er = rel[:, U].sum(axis=1)
    cr = rel[:, ~U].sum(axis=1)
    br = rel[:, Bn].sum(axis=1)
    mb = (~rel[:, Bn]).sum(axis=1)
    out = {
        "E_correct_releases": cr.mean(), "E_beneficial_releases": br.mean(), "E_erroneous_releases": er.mean(),
        "E_neutral_releases": rel[:, N].sum(axis=1).mean(),
        "FWER": (er >= 1).mean(), "E_missed_beneficial": mb.mean(),
        "adoption_fraction": rel.mean(), "family_adoption_prob": rel.all(axis=1).mean(),
        "n_unacceptable": int(U.sum()), "n_beneficial": int(Bn.sum()), "n_neutral": int(N.sum()), "K": K,
        "realised_gain_per_site": (rel * delta[None, :]).sum(axis=1).mean() / K,
        "harm_burden_per_site": (rel * np.where(U, delta, 0.0)[None, :]).sum(axis=1).mean() / K,
        "correct_release_rate": (rel[:, ~U].mean() if (~U).any() else np.nan),
        "beneficial_release_rate": (rel[:, Bn].mean() if Bn.any() else np.nan),
        "trial_sd_correct": cr.std(ddof=1), "trial_sd_erroneous": er.std(ddof=1), "trial_sd_beneficial": br.std(ddof=1),
    }
    if auc_c is not None and tau is not None:
        inad = np.asarray(auc_c) < tau
        out["E_inadequate_releases"] = rel[:, inad].sum(axis=1).mean()
        out["n_inadequate"] = int(inad.sum())
    return out


STATES = ("RELEASE", "R_N", "R_U", "R_V", "R_D", "R_C", "R_I")


def retention_reasons(stats_list, elig, rel_ni, rel_joint=None):
    """Per-site frequency of each decision state for the calibrated policy.

    RELEASE (joint claim if rel_joint is given, else NI claim); R_N cannot compute; R_U too few cases;
    R_V calibration not available (nuisance estimate outside the envelope); R_D possible degradation
    (upper 97.5% bound of Delta below -margin); R_C non-inferiority shown but absolute adequacy not shown;
    R_I non-inferiority not shown.
    """
    B, K = rel_ni.shape
    out = np.zeros((K, len(STATES)))
    final = rel_joint if rel_joint is not None else rel_ni
    for k, s in enumerate(stats_list):
        st = np.full(B, "R_I", dtype=object)
        if elig[k] == "R_N":
            st[:] = "R_N"
        elif elig[k] == "R_U":
            st[:] = "R_U"
        else:
            inside = s["inside"].astype(bool)
            st[~inside] = "R_V"
            st[inside & s["degrade_flag"].astype(bool)] = "R_D"
            if rel_joint is not None:
                st[rel_ni[:, k] & ~rel_joint[:, k]] = "R_C"
            st[final[:, k]] = "RELEASE"
        for j, name in enumerate(STATES):
            out[k, j] = np.mean(st == name)
    return out
