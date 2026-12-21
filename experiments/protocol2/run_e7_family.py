"""E7.2(b), E7.3(b), E7.4(b): direct family-level error on shared draws (protocol PU01-R1-E7 v1.0).

Usage: python3 -I run_e7_family.py <workers> [e7_2b|e7_3b|e7_4b ...]
"""
import os, sys, time
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e7common as C  # noqa: E402
from sitecal import federation  # noqa: E402

CHUNK = 2000
JOINT_MECH = ["binormal_gauss", "uneq_var_b0.6", "uneq_var_b1.5", "crossing_roc", "bi_t3", "ties_round20", "mixture_casemix"]
STRESS_MECH = ["binormal_gauss", "uneq_var_b0.6", "crossing_roc", "class_rho_pos_low", "class_rho_neg_low", "clayton_survival",
               "ties_round20", "mixture_casemix", "bi_t3"]
E74B = [("class_rho_pos_low", 0.62, 0.92, (15, 32)), ("class_rho_pos_low", 0.62, 0.92, (17, 76)),
        ("mixture_casemix", 0.62, 0.92, (15, 32)), ("mixture_casemix", 0.62, 0.92, (17, 76)),
        ("class_rho_pos_low", 0.85, 0.90, (17, 76)), ("class_rho_pos_low", 0.85, 0.90, (25, 75))]


def _site(n_pos, n_neg, mech, a0, delta, rho):
    return {"n_pos": n_pos, "n_neg": n_neg, "mech": mech, "a0": a0, "delta": delta, "rho": rho}


def cells(which):
    out = []
    if "e7_2b" in which:
        for g, m in enumerate(JOINT_MECH):
            for d, (a, b) in enumerate([(17, 76), (25, 75)]):
                for k, K in enumerate([3, 5, 10]):
                    for c, cfg in enumerate(["all_abs_boundary", "one_abs_boundary"]):
                        sites = [_site(a, b, m, 0.65, 0.05, 0.8) if (cfg == "all_abs_boundary" or j == 0) else _site(a, b, m, 0.75, 0.05, 0.8)
                                 for j in range(K)]
                        out.append({"exp": "e7_2b", "mech": m, "design": f"{a}x{b}", "K": K, "config": cfg, "a0": None, "rho": 0.8,
                                    "sites": sites, "joint": True, "seed": [C.SEED, 2, 1, g, d, k, c]})
    if "e7_3b" in which:
        for n, (a0, rho) in enumerate([(0.78, 0.92), (0.92, 0.98)]):
            for g, m in enumerate(STRESS_MECH):
                for d, (a, b) in enumerate([(17, 76), (25, 75)]):
                    for k, K in enumerate([5, 10]):
                        for c, cfg in enumerate(["all_boundary", "boundary_plus_inferior"]):
                            dl = [-C.MARGIN if (cfg == "all_boundary" or j < K // 2) else -C.MARGIN - 0.05 for j in range(K)]
                            out.append({"exp": "e7_3b", "mech": m, "design": f"{a}x{b}", "K": K, "config": cfg, "a0": a0, "rho": rho,
                                        "sites": [_site(a, b, m, a0, x, rho) for x in dl], "joint": False,
                                        "seed": [C.SEED, 3, 1, n, g, d, k, c]})
    if "e7_4b" in which:
        for s, (m, a0, rho, (a, b)) in enumerate(E74B):
            for k, K in enumerate([5, 10]):
                out.append({"exp": "e7_4b", "mech": m, "design": f"{a}x{b}", "K": K, "config": "all_boundary", "a0": a0, "rho": rho,
                            "sites": [_site(a, b, m, a0, -C.MARGIN, rho) for _ in range(K)], "joint": False, "seed": [C.SEED, 4, 1, s, k]})
    for c in out:
        c["id"] = f"{c['mech']}__{c['design']}__K{c['K']}__{c['config']}__A{c['a0']}__r{c['rho']}"
        c["M"] = 20000
    return out


def run(cell):
    path = os.path.join(C.out_dir(C.FOLDER[cell["exp"]]), cell["id"] + ".json")
    if os.path.exists(path):
        return "skip"
    M = C.n_rep(cell["M"])
    store = C.store()
    sites = [federation.site_spec(s["n_pos"], s["n_neg"], s["mech"], s["a0"], s["delta"], s["rho"], C.MARGIN) for s in cell["sites"]]
    delta = np.array([s["delta"] for s in sites]); auc_c = np.array([s["auc_c"] for s in sites])
    U = delta <= -C.MARGIN + 1e-12                      # NI null
    J = C.joint_null(delta, auc_c)                      # joint (NI or adequacy) null
    good = ~J                                           # sites where the joint claim is true
    bnd = np.isclose(delta, -C.MARGIN); inf = delta < -C.MARGIN - 1e-9
    taus = (C.TAU,) if cell["joint"] else ()
    rng = np.random.default_rng(cell["seed"])
    acc, a2 = {}, []
    done, t0 = 0, time.time()
    while done < M:
        bsz = min(CHUNK, M - done)
        pol, stl, elig = federation.simulate(rng, sites, bsz, C.MARGIN, store, taus=taus, tau=C.TAU)
        pol["P5m_cal_holm_abstain_in_m"] = C.p5m(stl, elig)
        for name, rel in pol.items():
            a = acc.setdefault(name, {"fwer": 0, "fwer_joint": 0, "site_rel": np.zeros(len(sites)), "good_rel_sum": 0.0})
            a["fwer"] += int(rel[:, U].any(axis=1).sum())
            a["fwer_joint"] += int(rel[:, J].any(axis=1).sum())
            a["site_rel"] += rel.sum(axis=0)
            if good.any():
                a["good_rel_sum"] += float(rel[:, good].mean(axis=1).sum())
        if bnd.any() and inf.any():
            r5 = pol["P5_cal_holm"]
            a2.append(r5[:, inf].mean(axis=1) - r5[:, bnd].mean(axis=1))
        done += bsz
    res = {**cell, "M": M, "smoke": C.SMOKE, "deltas": delta.tolist(), "auc_c": auc_c.tolist(), "policies": {}}
    for name, a in acc.items():
        res["policies"][name] = {"fwer": a["fwer"] / M, "fwer_wilson": C.wilson(a["fwer"], M) if U.any() else None,
                                 "fwer_joint": a["fwer_joint"] / M, "fwer_joint_wilson": C.wilson(a["fwer_joint"], M),
                                 "site_release_rate": (a["site_rel"] / M).tolist(),
                                 "release_rate_joint_true_sites": a["good_rel_sum"] / M if good.any() else None}
    if a2:
        x = np.concatenate(a2)
        res["A2_P5_inferior_minus_boundary"] = {"mean": float(x.mean()), "se": float(x.std(ddof=1) / np.sqrt(len(x)))}
    res["seconds"] = time.time() - t0
    C.dump(path, res)
    return f"{cell['exp']}/{cell['id']} {time.time() - t0:.0f}s"


if __name__ == "__main__":
    which = sys.argv[2:] or ["e7_2b", "e7_3b", "e7_4b"]
    cl = cells(which)
    cl.sort(key=lambda c: -c["K"] * sum(s["n_pos"] + s["n_neg"] for s in c["sites"][:1]))
    print(time.strftime("%H:%M:%S"), "start", which, len(cl), "cells", "smoke" if C.SMOKE else "definitive", flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 10) as pool:
        for i, msg in enumerate(pool.imap_unordered(run, cl)):
            if i % 15 == 0:
                print(time.strftime("%H:%M:%S"), i, msg, flush=True)
    print(time.strftime("%H:%M:%S"), "E7 family DONE", which, len(cl), "cells", flush=True)
