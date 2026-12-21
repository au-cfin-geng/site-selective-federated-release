"""E2 (protocol §4): component-level validity map under M0 off-grid and independent mechanisms. Seed root 20261103."""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np
from sitecal import calib, core, dgp, policies
from sitecal import paths as P
OUT = P.outdir("06_ROBUSTNESS_VALIDATION", "e2_cells")
STORE = None
SEED, M, CHUNK, MARGIN = 20261103, 60000, 4000, 0.05
MECHS = ["binormal_gauss", "monotone_logistic", "uneq_var_b0.6", "uneq_var_b1.5", "crossing_roc", "class_rho_pos_low",
         "class_rho_neg_low", "t3_copula", "clayton", "clayton_survival", "ties_round20", "floor_mass0.4", "mixture_casemix", "bi_t3"]
DESIGNS = [(15, 32), (17, 76), (25, 75), (50, 150)]
A0S, RHOS = [0.62, 0.78, 0.88], [0.5, 0.92]
LEV = [0.05 / j for j in range(1, 11)]
LEV_RAW = LEV + [0.025 / j for j in range(1, 11)]

def cells():
    out = []
    for mi, m in enumerate(MECHS):
        for di, (a, b) in enumerate(DESIGNS):
            for ai, a0 in enumerate(A0S):
                for ri, rho in enumerate(RHOS):
                    out.append({"id": f"{m}|{a}x{b}|A{a0}|r{rho}", "mech": m, "n_pos": a, "n_neg": b, "a0": a0, "rho": rho,
                                "seed": [SEED, 0 if m == "monotone_logistic" else mi, di, ai, ri]})
    for di, (a, b) in enumerate(DESIGNS):
        out.append({"id": f"plasmode_heart|{a}x{b}", "mech": "plasmode_heart", "n_pos": a, "n_neg": b, "a0": None, "rho": None,
                    "seed": [SEED, 99, di, 0, 0]})
    return out

def run(cell):
    global STORE
    if STORE is None:
        STORE = calib.TableStore(P.legacy("04_STATISTICAL_METHOD", "tables"))
    path = os.path.join(OUT, cell["id"].replace("|", "__") + ".json")
    if os.path.exists(path):
        return "skip"
    try:
        if cell["mech"] == "plasmode_heart":
            z = np.load(P.legacy("07_CLINICAL_VALIDATION", "fed_heart_disease", "results", "plasmode_population.npz"))
            spec = dgp.make_plasmode_spec(z["score_candidate"], z["score_incumbent"], z["y"], -MARGIN)
        else:
            spec = dgp.make_spec(cell["mech"], cell["a0"], -MARGIN, cell["rho"])
    except ValueError as e:
        json.dump({**cell, "infeasible": str(e)}, open(path, "w")); return "infeasible " + cell["id"]
    rng = np.random.default_rng(cell["seed"])
    keys = ["p_raw", "p_cal", "p_bb", "p_plug", "p_env", "p_t"]
    cnt = {k: np.zeros(len(LEV_RAW if k == "p_raw" else LEV), np.int64) for k in keys}
    cnt_in = {k: np.zeros(len(LEV), np.int64) for k in ("p_cal", "p_bb", "p_plug")}
    inside_n, rho_sum, a_sum, done = 0, 0.0, 0.0, 0
    t0 = time.time()
    while done < M:
        bsz = min(CHUNK, M - done)
        d = dgp.simulate_site(rng, bsz, cell["n_pos"], cell["n_neg"], spec)
        st = policies.site_statistics([d], MARGIN, STORE, taus=())[0]
        ins = st["inside"].astype(bool); inside_n += int(ins.sum())
        rho_sum += float(np.nansum(st["rho_hat"])); a_sum += float(st["auc_0"].sum())
        for k in keys:
            lv = LEV_RAW if k == "p_raw" else LEV
            cnt[k] += np.array([(st[k] <= l).sum() for l in lv])
        for k in cnt_in:
            cnt_in[k] += np.array([((st[k] <= l) & ins).sum() for l in LEV])
        done += bsz
    res = {**cell, "M": M, "spec_auc_c": spec["auc_c"], "spec_auc_0": spec["auc_0"], "levels": LEV, "levels_raw": LEV_RAW,
           "counts": {k: v.tolist() for k, v in cnt.items()}, "counts_inside": {k: v.tolist() for k, v in cnt_in.items()},
           "inside_rate": inside_n / M, "mean_rho_hat": rho_sum / M, "mean_auc0_hat": a_sum / M, "seconds": time.time() - t0}
    json.dump(res, open(path, "w"))
    return f"{cell['id']} {time.time()-t0:.0f}s"

if __name__ == "__main__":
    cl = cells()
    if not all(os.path.exists(os.path.join(OUT, c["id"].replace("|", "__") + ".json")) for c in cl if c["mech"] == "plasmode_heart"):
        P.require_plasmode()
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 10) as pool:
        for i, msg in enumerate(pool.imap_unordered(run, cl)):
            if i % 20 == 0 or "infeasible" in msg:
                print(time.strftime("%H:%M:%S"), i, msg, flush=True)
    print("E2 DONE", len(cl), "cells", flush=True)
