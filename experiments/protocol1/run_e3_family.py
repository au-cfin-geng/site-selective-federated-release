"""E3 (protocol §5): direct family-level error control. Seed root 20261104; M = 20,000 per cell; shared draws."""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np
from sitecal import calib, core, federation, policies
from sitecal import paths as P
OUT = P.outdir("06_ROBUSTNESS_VALIDATION", "e3_cells")
SEED, M, CHUNK, MARGIN = 20261104, 20000, 2000, 0.05
STORE = None
PLASMODE = None


def deltas_for(config, K):
    d = np.full(K, -MARGIN)
    if config == "one_boundary_rest_ok":
        d[1:] = 0.05
    elif config == "several_boundary":
        d[K // 2:] = 0.05
    elif config == "boundary_plus_inferior":
        d[K // 2:] = -MARGIN - 0.05
    return d


def cells():
    out = []
    for K in (3, 5, 10):                                                    # (a) original 60-cell grid
        for (a, b) in [(15, 45), (17, 76), (30, 90), (50, 150)]:
            for cfg in ["all_boundary", "one_boundary_rest_ok", "several_boundary", "boundary_plus_inferior", "nonestimable_excluded"]:
                out.append({"block": "a_original_grid", "K": K, "n_pos": a, "n_neg": b, "config": cfg, "mech": "binormal_gauss", "a0": 0.75, "rho": 0.6})
    for (a, b) in [(20, 20), (25, 75)]:                                     # (b) eligible fresh cells
        for a0 in (0.65, 0.85):
            for rho in (0.3, 0.8):
                for K in (2, 4, 7):
                    for cfg in ("all_boundary", "several_boundary"):
                        out.append({"block": "b_fresh_eligible", "K": K, "n_pos": a, "n_neg": b, "config": cfg, "mech": "binormal_gauss", "a0": a0, "rho": rho})
    for mech in ["binormal_gauss", "uneq_var_b0.6", "crossing_roc", "class_rho_neg_low", "clayton_survival", "ties_round20",
                 "mixture_casemix", "bi_t3", "plasmode_heart"]:                # (c) mechanism stress families
        for (a, b) in [(17, 76), (25, 75)]:
            for K in (5, 10):
                out.append({"block": "c_mechanism_stress", "K": K, "n_pos": a, "n_neg": b, "config": "all_boundary", "mech": mech, "a0": 0.85, "rho": 0.9})
    for i, c in enumerate(out):
        c["id"] = f"{c['block']}|{c['mech']}|{c['n_pos']}x{c['n_neg']}|K{c['K']}|{c['config']}|A{c['a0']}|r{c['rho']}"
        c["seed"] = [SEED, i]
    return out


def run(cell):
    global STORE, PLASMODE
    if STORE is None:
        STORE = calib.TableStore(P.legacy("04_STATISTICAL_METHOD", "tables"))
        z = np.load(P.legacy("07_CLINICAL_VALIDATION", "fed_heart_disease", "results", "plasmode_population.npz"))
        PLASMODE = (z["score_candidate"], z["score_incumbent"], z["y"])
    path = os.path.join(OUT, cell["id"].replace("|", "__") + ".json")
    if os.path.exists(path):
        return "skip"
    K = cell["K"]; dl = deltas_for(cell["config"], K)
    sites = []
    for k in range(K):
        n_pos = 0 if (cell["config"] == "nonestimable_excluded" and k == 0) else cell["n_pos"]
        sites.append(federation.site_spec(n_pos, cell["n_neg"], cell["mech"], cell["a0"], dl[k], cell["rho"], MARGIN, PLASMODE))
    truth_unacc = np.array([(s["delta"] <= -MARGIN + 1e-12) and policies.screen(s["n_pos"], s["n_neg"]) == "ELIGIBLE" for s in sites])
    truth_acc = np.array([s["delta"] > 1e-12 for s in sites])
    rng = np.random.default_rng(cell["seed"])
    acc = {}
    done, t0 = 0, time.time()
    while done < M:
        bsz = min(CHUNK, M - done)
        pol, stl, elig = federation.simulate(rng, sites, bsz, MARGIN, STORE, taus=())
        for name, rel in pol.items():
            a = acc.setdefault(name, {"fwer": 0, "power_sum": 0.0, "adopt_sum": 0.0})
            a["fwer"] += int((rel & truth_unacc[None, :]).any(axis=1).sum())
            if truth_acc.any():
                a["power_sum"] += float(rel[:, truth_acc].mean(axis=1).sum())
            a["adopt_sum"] += float(rel.mean(axis=1).sum())
        done += bsz
    res = {**cell, "M": M, "deltas": dl.tolist(), "policies": {}}
    for name, a in acc.items():
        lo, hi = core.wilson(a["fwer"], M)
        res["policies"][name] = {"fwer": a["fwer"] / M, "fwer_wilson": [float(lo), float(hi)],
                                 "power": a["power_sum"] / M if truth_acc.any() else None, "adoption": a["adopt_sum"] / M}
    res["seconds"] = time.time() - t0
    json.dump(res, open(path, "w"))
    return f"{cell['id']} {time.time()-t0:.0f}s"


if __name__ == "__main__":
    P.require_plasmode()
    cl = cells()
    cl.sort(key=lambda c: -c["K"] * (c["n_pos"] + c["n_neg"]))
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 10) as pool:
        for i, msg in enumerate(pool.imap_unordered(run, cl)):
            if i % 15 == 0:
                print(time.strftime("%H:%M:%S"), i, msg, flush=True)
    print("E3 DONE", len(cl), "cells", flush=True)
