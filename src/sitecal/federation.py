"""Federation-level simulation: all policies applied to shared draws of K sites."""
import numpy as np

from . import dgp, policies


def _dummy(B, taus):
    one = np.ones(B)
    d = {k: one.copy() for k in ("p_raw", "p_t", "p_cal", "p_bb", "p_env", "p_plug")}
    d.update({"inside": np.zeros(B, bool), "degrade_flag": np.zeros(B, bool), "auc_c": np.zeros(B), "auc_0": np.zeros(B),
              "se_c": np.zeros(B), "delta": np.zeros(B), "se_delta": np.ones(B), "rho_hat": np.zeros(B)})
    for t in taus:
        d[f"p_abs_raw_{t}"] = one.copy(); d[f"p_abs_cal_{t}"] = one.copy()
    return d


def site_spec(n_pos, n_neg, mech, auc_0, delta, rho, margin=0.05, plasmode=None):
    """Build a site dict; mech='plasmode_heart' needs `plasmode` = (score_candidate, score_incumbent, y)."""
    spec = None
    if n_pos > 0 and n_neg > 0:
        if mech == "plasmode_heart":
            spec = dgp.make_plasmode_spec(plasmode[0], plasmode[1], plasmode[2], delta)
        else:
            spec = dgp.make_spec(mech, auc_0, delta, rho)
    auc_c = spec["auc_c"] if spec is not None else auc_0 + delta
    return {"n_pos": int(n_pos), "n_neg": int(n_neg), "spec": spec, "delta": float(delta), "auc_c": float(auc_c),
            "auc_0": float(spec["auc_0"] if spec is not None else auc_0)}


def simulate(rng, sites, B, margin, store, taus=(0.70,), alpha=0.05, alpha_eff=0.025, tau=0.70):
    draws, stats_list, elig = [], [], []
    for s in sites:
        e = policies.screen(s["n_pos"], s["n_neg"])
        elig.append(e)
        d = None
        if s["n_pos"] > 0 and s["n_neg"] > 0:
            d = dgp.simulate_site(rng, B, s["n_pos"], s["n_neg"], s["spec"])
            draws.append(d)
        if e == "ELIGIBLE":
            stats_list.append(policies.site_statistics([d], margin, store, taus=taus)[0])
        else:
            stats_list.append(_dummy(B, taus))
    pooled = policies.pooled_pvalue(draws, margin) if draws else None
    pol = policies.apply_policies(stats_list, elig, alpha=alpha, alpha_eff=alpha_eff, tau=tau, pooled_p=pooled)
    return pol, stats_list, elig


def frontier(stats_list, elig, alphas):
    """Releases of the site-level procedure families at several nominal levels (same draws)."""
    B = len(stats_list[0]["p_raw"])
    E = np.array([e == "ELIGIBLE" for e in elig])[None, :].repeat(B, axis=0)
    get = lambda k: np.column_stack([s[k] for s in stats_list])
    p_raw, p_cal = get("p_raw"), get("p_cal")
    Ev = E & get("inside").astype(bool)
    m = np.maximum(E.sum(axis=1, keepdims=True), 1)
    out = {}
    for a in alphas:
        out[("P1_local", a)] = E & (p_raw <= a)
        out[("P2_bonf", a)] = E & (p_raw <= a / m)
        out[("P3_holm", a)] = policies.holm(p_raw, a, E)
        out[("P5_cal_holm", a)] = policies.holm(p_cal, a, Ev)
    return out
