"""Exploratory ROC-slope series for the calibrated test (Protocol 7).

Protocol (written before the run): 19_FINAL_INDEPENDENT_REVIEW/protocols/PROTOCOL_SLOPE_SERIES.md
Same design, statistics and calibration tables as the archived single-site validity experiment (run_e2_validity.py);
only the mechanisms (binormal slopes passed directly) and the seed root differ. No patient-level data.
Usage: python3 -I run_slope_series.py <workers>          (run)
       python3 -I run_slope_series.py check              (regression check against archived cells)
"""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); METHOD = os.path.dirname(HERE); ROOT = os.path.dirname(METHOD)
from sitecal import calib, dgp, policies  # noqa: E402
from sitecal import paths as P  # noqa: E402

SEED, M, CHUNK, MARGIN = 20261122, 60000, 4000, 0.05
MECHS = [("S1 common slope 0.9", 0.9, 0.9), ("S2 common slope 0.8", 0.8, 0.8), ("S3 common slope 0.7", 0.7, 0.7),
         ("S4 mild difference, candidate lower", 0.85, 1.15), ("S5 mild difference, candidate higher", 1.15, 0.85),
         ("S6 reversed crossing", 1.3, 0.7)]
DESIGNS = [(15, 32), (17, 76), (25, 75), (50, 150)]
A0S, RHOS = [0.62, 0.78, 0.88], [0.5, 0.92]
LEV = [0.05 / j for j in range(1, 11)]
LEV_RAW = LEV + [0.025 / j for j in range(1, 11)]
OUT = P.legacy("19_FINAL_INDEPENDENT_REVIEW", "results", "slope_cells")
STORE = None


def slope_spec(a0, rho, b_c, b_0):
    """The archived binormal generator with the two slopes passed directly (cf. dgp.make_spec, binormal branch)."""
    spec = dgp.make_spec("binormal_gauss", a0, -MARGIN, rho)
    s_c, s_0 = 1.0 / b_c, 1.0 / b_0
    spec["m_c"] = {"kind": "binormal", "mu": dgp._mu_for_auc(spec["auc_c"], s_c), "sigma": s_c}
    spec["m_0"] = {"kind": "binormal", "mu": dgp._mu_for_auc(spec["auc_0"], s_0), "sigma": s_0}
    spec["name"] = f"slopes_{b_c}_{b_0}"
    return spec


def simulate(spec, n_pos, n_neg, seed):
    global STORE
    if STORE is None:
        STORE = calib.TableStore(P.legacy("04_STATISTICAL_METHOD", "tables"))
    rng = np.random.default_rng(seed)
    keys = ["p_raw", "p_cal", "p_bb", "p_plug", "p_env", "p_t"]
    cnt = {k: np.zeros(len(LEV_RAW if k == "p_raw" else LEV), np.int64) for k in keys}
    cnt_in = {k: np.zeros(len(LEV), np.int64) for k in ("p_cal", "p_bb", "p_plug")}
    inside_n, rho_sum, a_sum, done = 0, 0.0, 0.0, 0
    while done < M:
        bsz = min(CHUNK, M - done)
        d = dgp.simulate_site(rng, bsz, n_pos, n_neg, spec)
        st = policies.site_statistics([d], MARGIN, STORE, taus=())[0]
        ins = st["inside"].astype(bool); inside_n += int(ins.sum())
        rho_sum += float(np.nansum(st["rho_hat"])); a_sum += float(st["auc_0"].sum())
        for k in keys:
            lv = LEV_RAW if k == "p_raw" else LEV
            cnt[k] += np.array([(st[k] <= l).sum() for l in lv])
        for k in cnt_in:
            cnt_in[k] += np.array([((st[k] <= l) & ins).sum() for l in LEV])
        done += bsz
    return {"M": M, "spec_auc_c": spec["auc_c"], "spec_auc_0": spec["auc_0"], "levels": LEV, "levels_raw": LEV_RAW,
            "counts": {k: v.tolist() for k, v in cnt.items()}, "counts_inside": {k: v.tolist() for k, v in cnt_in.items()},
            "inside_rate": inside_n / M, "mean_rho_hat": rho_sum / M, "mean_auc0_hat": a_sum / M}


def cells():
    out = []
    for mi, (name, b_c, b_0) in enumerate(MECHS):
        for di, (a, b) in enumerate(DESIGNS):
            for ai, a0 in enumerate(A0S):
                for ri, rho in enumerate(RHOS):
                    out.append({"id": f"S{mi+1}|{a}x{b}|A{a0}|r{rho}", "mech": name, "b_c": b_c, "b_0": b_0, "n_pos": a, "n_neg": b,
                                "a0": a0, "rho": rho, "seed": [SEED, mi, di, ai, ri]})
    return out


def run(cell):
    path = os.path.join(OUT, cell["id"].replace("|", "__") + ".json")
    if os.path.exists(path):
        return "skip"
    t0 = time.time()
    res = simulate(slope_spec(cell["a0"], cell["rho"], cell["b_c"], cell["b_0"]), cell["n_pos"], cell["n_neg"], cell["seed"])
    json.dump({**cell, **res, "seconds": time.time() - t0}, open(path, "w"))
    return f"{cell['id']} {time.time()-t0:.0f}s"


def regression_check():
    """Archived seed + slopes passed directly must reproduce archived E2 counts exactly."""
    e2 = P.legacy("06_ROBUSTNESS_VALIDATION", "e2_cells")
    arch_mechs = ["binormal_gauss", "monotone_logistic", "uneq_var_b0.6", "uneq_var_b1.5", "crossing_roc"]
    tests = [("binormal_gauss", 1.0, 1.0, 0.88, 0.92), ("uneq_var_b0.6", 0.6, 0.6, 0.78, 0.92), ("crossing_roc", 0.7, 1.3, 0.88, 0.5)]
    ok = True
    for mech, b_c, b_0, a0, rho in tests:
        mi, di, ai, ri = arch_mechs.index(mech), 1, A0S.index(a0), RHOS.index(rho)
        arch = json.load(open(os.path.join(e2, f"{mech}__17x76__A{a0}__r{rho}.json")))
        assert arch["seed"] == [20261103, mi, di, ai, ri], arch["seed"]
        res = simulate(slope_spec(a0, rho, b_c, b_0), 17, 76, arch["seed"])
        same = all(res["counts"][k] == arch["counts"][k] for k in res["counts"]) and res["counts_inside"] == arch["counts_inside"]
        print(f"regression {mech} 17x76 A{a0} r{rho}: {'IDENTICAL' if same else 'DIFFERENT'} "
              f"(p_cal counts at 0.005: {res['counts']['p_cal'][9]} vs {arch['counts']['p_cal'][9]})", flush=True)
        ok &= same
    return ok


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        sys.exit(0 if regression_check() else 1)
    cl = cells()
    t0 = time.time()
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 10) as pool:
        for i, msg in enumerate(pool.imap_unordered(run, cl)):
            if i % 12 == 0:
                print(time.strftime("%H:%M:%S"), i, msg, flush=True)
    print("SLOPE SERIES DONE", len(cl), "cells", f"{time.time()-t0:.0f}s", flush=True)
