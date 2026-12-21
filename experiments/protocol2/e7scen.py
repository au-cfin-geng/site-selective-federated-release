"""Scenario simulation shared by E7.5 and E7.6.

`simulate_scenario` repeats the accumulation of `run_e4_benchmark.run` call for call (same chunks, same order of random
draws), so that on the E4 streams it regenerates the archived draws. The extended quantities are computed from the same
per-replicate statistics and draw no random numbers.
"""
import os
import numpy as np
import e7common as C
from sitecal import federation, policies

CHUNK = int(os.environ.get("E7_CHUNK", 2000))        # E7_CHUNK: development tests of the multi-chunk path only
E4_ALPHAS = [0.005, 0.01, 0.025, 0.05, 0.10]
EXT_ALPHAS = [0.001, 0.0025, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.06, 0.07, 0.08, 0.10, 0.15, 0.20]
EXT_PROCS = ["P1_local", "P1c_local_cal", "P2_bonf", "P2c_bonf_cal", "P3_holm", "P5_cal_holm", "P5s_bb_holm"]
P5M = "P5m_cal_holm_abstain_in_m"


def make_sites(sc):
    K = len(sc["delta"])
    return [federation.site_spec(sc["n_pos"][k], sc["n_neg"][k], sc["mech"], sc["a0"][k], sc["delta"][k], sc["rho"][k], sc["margin"])
            for k in range(K)]


def ext_releases(stl, elig, alphas):
    """Releases of the frontier procedures at each level (extends federation.frontier with P1c, P2c and P5s)."""
    B = len(stl[0]["p_raw"])
    E = np.array([e == "ELIGIBLE" for e in elig])[None, :].repeat(B, axis=0)
    get = lambda k: np.column_stack([s[k] for s in stl])
    p_raw, p_cal, p_bb = get("p_raw"), get("p_cal"), get("p_bb")
    Ev = E & get("inside").astype(bool)
    m = np.maximum(E.sum(axis=1, keepdims=True), 1); mv = np.maximum(Ev.sum(axis=1, keepdims=True), 1)
    out = {}
    for a in alphas:
        out[("P1_local", a)] = E & (p_raw <= a)
        out[("P1c_local_cal", a)] = Ev & (p_cal <= a)
        out[("P2_bonf", a)] = E & (p_raw <= a / m)
        out[("P2c_bonf_cal", a)] = Ev & (p_cal <= a / mv)
        out[("P3_holm", a)] = policies.holm(p_raw, a, E)
        out[("P5_cal_holm", a)] = policies.holm(p_cal, a, Ev)
        out[("P5s_bb_holm", a)] = policies.holm(p_bb, a, Ev)
    return out


def simulate_scenario(sc, seed, M, store, with_frontier=True):
    sites = make_sites(sc)
    margin = sc["margin"]
    delta = np.array(sc["delta"], float)
    U = delta <= -margin + 1e-12; Bn = delta > 1e-12
    taus = (C.TAU,) if margin == 0.05 else ()
    rng = np.random.default_rng(seed)
    rel_all, front, reasons = {}, {}, {}
    ext_err, ext_ben, ext_ok = [], [], True
    done = 0
    while done < M:
        bsz = min(CHUNK, M - done)
        pol, stl, elig = federation.simulate(rng, sites, bsz, margin, store, taus=taus, tau=C.TAU)
        for k, v in pol.items():
            rel_all.setdefault(k, []).append(v)
        rel_all.setdefault(P5M, []).append(C.p5m(stl, elig))
        if margin == 0.05:
            if with_frontier:
                for k, v in federation.frontier(stl, elig, E4_ALPHAS).items():
                    front.setdefault(k, []).append(v)
                ex = ext_releases(stl, elig, EXT_ALPHAS)
                # the extended frontier must reproduce the library's own policies at their nominal levels
                ext_ok = ext_ok and all(np.array_equal(ex[(p, 0.05)], pol[p]) for p in EXT_PROCS) \
                    and np.array_equal(ex[("P3_holm", 0.025)], pol["P4_holm_025"])
                ext_err.append(np.array([[ex[(p, a)][:, U].any(axis=1) for a in EXT_ALPHAS] for p in EXT_PROCS]))
                ext_ben.append(np.array([[ex[(p, a)][:, Bn].sum(axis=1) for a in EXT_ALPHAS] for p in EXT_PROCS], dtype=np.int16))
            rr = {"P5_cal_holm": policies.retention_reasons(stl, elig, pol["P5_cal_holm"])}
            if "P6_cal_holm_abs" in pol:
                rr["P6_cal_holm_abs"] = policies.retention_reasons(stl, elig, pol["P5_cal_holm"], pol["P6_cal_holm_abs"])
            for k, v in rr.items():
                reasons[k] = reasons.get(k, 0) + v * bsz
        done += bsz
    R = {k: np.vstack(v) for k, v in rel_all.items()}
    ext = None
    if ext_err:
        ext = {"err_any": np.concatenate(ext_err, axis=-1), "n_ben": np.concatenate(ext_ben, axis=-1), "consistent": bool(ext_ok)}
    return sites, R, front, reasons, ext


def e4_result(sc, M, sites, R, front, reasons):
    """The result dict of run_e4_benchmark.run, built from the same accumulators (used for verification)."""
    margin = sc["margin"]
    delta = np.array(sc["delta"]); auc_c = np.array([s["auc_c"] for s in sites])
    res = {"metrics": {}, "paired_vs_P5": {}}
    for k, rel in R.items():
        if k == P5M:
            continue
        res["metrics"][k] = policies.metrics(rel, delta, margin, auc_c=auc_c, tau=C.TAU)
        res["metrics"][k]["site_release_rate"] = rel.mean(axis=0).tolist()
    U = delta <= -margin + 1e-12; Bn = delta > 1e-12
    r5 = R["P5_cal_holm"]
    for k, rel in R.items():
        if k == P5M:
            continue
        dif_b = r5[:, Bn].sum(1) - rel[:, Bn].sum(1); dif_e = r5[:, U].sum(1) - rel[:, U].sum(1); dif_c = r5[:, ~U].sum(1) - rel[:, ~U].sum(1)
        res["paired_vs_P5"][k] = {"d_beneficial": [float(dif_b.mean()), float(dif_b.std(ddof=1) / np.sqrt(M))],
                                  "d_erroneous": [float(dif_e.mean()), float(dif_e.std(ddof=1) / np.sqrt(M))],
                                  "d_correct": [float(dif_c.mean()), float(dif_c.std(ddof=1) / np.sqrt(M))]}
    if front:
        res["frontier"] = {}
        for (k, a), v in front.items():
            rel = np.vstack(v)
            res["frontier"][f"{k}@{a}"] = {"fwer": float(((rel & U[None, :]).any(1)).mean()),
                                            "beneficial_rate": float(rel[:, Bn].mean()) if Bn.any() else None,
                                            "E_erroneous": float(rel[:, U].sum(1).mean()), "E_beneficial": float(rel[:, Bn].sum(1).mean())}
    res["retention_reasons"] = {k: {"states": list(policies.STATES), "by_site": (v / M).tolist()} for k, v in reasons.items()}
    return res


def extended_result(sc, M, sites, R):
    """E7 additions: P5m metrics, paired contrasts against P5 for five release types, and the joint-claim FWER."""
    margin = sc["margin"]
    delta = np.array(sc["delta"], float); auc_c = np.array([s["auc_c"] for s in sites])
    U = delta <= -margin + 1e-12; Bn = delta > 1e-12; N = ~U & ~Bn
    inad = auc_c < C.TAU; J = C.joint_null(delta, auc_c, margin)
    out = {"P5m_metrics": policies.metrics(R[P5M], delta, margin, auc_c=auc_c, tau=C.TAU), "paired_vs_P5_ext": {}, "joint_claim_fwer": {}}
    out["P5m_metrics"]["site_release_rate"] = R[P5M].mean(axis=0).tolist()
    r5 = R["P5_cal_holm"]
    sets = {"beneficial": Bn, "erroneous": U, "neutral": N, "correct": ~U, "inadequate": inad, "joint_null": J}
    for k, rel in R.items():
        d = {}
        for name, msk in sets.items():
            x = r5[:, msk].sum(1) - rel[:, msk].sum(1)
            d[name] = [float(x.mean()), float(x.std(ddof=1) / np.sqrt(M))]
        out["paired_vs_P5_ext"][k] = d
        k_err = rel[:, J].any(axis=1)
        out["joint_claim_fwer"][k] = {"fwer": float(k_err.mean()), "wilson": C.wilson(int(k_err.sum()), M)}
    return out
