"""E7.1, E7.2(a), E7.3(a), E7.4(a): component-level cells (protocol PU01-R1-E7 v1.0).

Usage: python3 -I run_e7_component.py <workers> [e7_1|e7_2a|e7_3a|e7_4a ...]
"""
import os, sys, time
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e7common as C  # noqa: E402
from sitecal import calib, core, dgp, policies  # noqa: E402

E2_DESIGNS = [(15, 32), (17, 76), (25, 75), (50, 150)]
MECH12 = ["uneq_var_b0.6", "uneq_var_b1.5", "crossing_roc", "class_rho_pos_low", "class_rho_neg_low", "t3_copula", "clayton",
          "clayton_survival", "ties_round20", "floor_mass0.4", "mixture_casemix", "bi_t3"]
ABS_MECH = ["binormal_gauss", "uneq_var_b0.6", "uneq_var_b1.5", "crossing_roc", "bi_t3", "ties_round20", "floor_mass0.4", "mixture_casemix"]
DESIGNS6 = E2_DESIGNS + [(33, 56), (48, 56)]
NI_KEYS = ["p_raw", "p_cal", "p_bb", "p_plug", "p_env", "p_t"]
COND_KEYS = ["p_cal", "p_bb", "p_plug"]


def cells(which):
    out = []
    if "e7_1" in which:
        for d, (a, b) in enumerate(DESIGNS6):
            for ai, a0 in enumerate([0.62, 0.78, 0.88, 0.92, 0.94]):
                for ri, rho in enumerate([0.50, 0.92, 0.96, 0.98]):
                    out.append({"exp": "e7_1", "kind": "ni", "mech": "binormal_gauss", "n_pos": a, "n_neg": b, "a0": a0, "rho": rho,
                                "gap": None, "M": 100000, "seed": [C.SEED, 1, d, ai, ri], "with_coverage": True})
    if "e7_2a" in which:
        for g, m in enumerate(ABS_MECH):
            for d, (a, b) in enumerate(DESIGNS6):
                for t, tau in enumerate([0.60, 0.70, 0.80]):
                    out.append({"exp": "e7_2a", "kind": "abs", "mech": m, "n_pos": a, "n_neg": b, "tau": tau,
                                "M": 60000, "seed": [C.SEED, 2, 0, g, d, t]})
    if "e7_3a" in which:
        for g, m in enumerate(MECH12):
            for d, (a, b) in enumerate(E2_DESIGNS):
                for ai, a0 in enumerate([0.78, 0.92, 0.94]):
                    for ri, rho in enumerate([0.96, 0.98]):
                        out.append({"exp": "e7_3a", "kind": "ni", "mech": m, "n_pos": a, "n_neg": b, "a0": a0, "rho": rho,
                                    "gap": None, "M": 60000, "seed": [C.SEED, 3, 0, g, d, ai, ri], "with_coverage": False})
    if "e7_4a" in which:
        for d, (a, b) in enumerate([(15, 32), (17, 76), (25, 75)]):
            for ai, a0 in enumerate([0.55, 0.62, 0.70]):
                for ri, rho in enumerate([0.80, 0.92]):
                    for h, gap in enumerate([0.2, 0.4, 0.6]):
                        out.append({"exp": "e7_4a", "kind": "ni", "mech": "class_rho_pos_low", "n_pos": a, "n_neg": b, "a0": a0,
                                    "rho": rho, "gap": gap, "M": 60000, "seed": [C.SEED, 4, 0, d, ai, ri, h], "with_coverage": False})
    for c in out:
        tail = f"tau{c['tau']}" if c["kind"] == "abs" else f"A{c['a0']}__r{c['rho']}" + (f"__g{c['gap']}" if c["gap"] is not None else "")
        c["id"] = f"{c['mech']}__{c['n_pos']}x{c['n_neg']}__{tail}"
    return out


def _ni_cell(cell, spec, M, rng):
    store = C.store()
    cnt = {k: np.zeros(len(C.LEV + C.LEV025) if k == "p_raw" else len(C.LEV), np.int64) for k in NI_KEYS}
    cnt_in = {k: np.zeros(len(C.LEV), np.int64) for k in COND_KEYS}
    cov = {"joint": 0, "a0": 0, "rho": 0}
    inside_n, done, chunk = 0, 0, 4000
    rho_all, a_all = [], []
    while done < M:
        bsz = min(chunk, M - done)
        d = dgp.simulate_site(rng, bsz, cell["n_pos"], cell["n_neg"], spec)
        st = policies.site_statistics([d], C.MARGIN, store, taus=())[0]
        ins = st["inside"].astype(bool)
        inside_n += int(ins.sum())
        rho_all.append(np.asarray(st["rho_hat"], float)); a_all.append(np.asarray(st["auc_0"], float))
        for k in NI_KEYS:
            lv = C.LEV + C.LEV025 if k == "p_raw" else C.LEV
            cnt[k] += np.array([(st[k] <= l).sum() for l in lv])
        for k in COND_KEYS:
            cnt_in[k] += np.array([((st[k] <= l) & ins).sum() for l in C.LEV])
        if cell.get("with_coverage"):
            r = core.delong_paired(*d)
            rho_hat, zbar, se_z = core.within_class_rho(*d)
            a_lo, a_hi, r_lo, r_hi = calib.nuisance_box(r, rho_hat, zbar, se_z)
            ca = (a_lo <= cell["a0"]) & (cell["a0"] <= a_hi)
            cr = (r_lo <= cell["rho"]) & (cell["rho"] <= r_hi)
            cov["joint"] += int((ca & cr).sum()); cov["a0"] += int(ca.sum()); cov["rho"] += int(cr.sum())
        done += bsz
    rho_all, a_all = np.concatenate(rho_all), np.concatenate(a_all)
    res = {"levels": C.LEV, "levels_raw": C.LEV + C.LEV025, "counts": {k: v.tolist() for k, v in cnt.items()},
           "counts_inside": {k: v.tolist() for k, v in cnt_in.items()}, "inside_n": inside_n, "inside_rate": inside_n / M,
           "rho_hat_mean": float(np.nanmean(rho_all)), "rho_hat_quartiles": np.nanquantile(rho_all, [0.25, 0.5, 0.75]).tolist(),
           "auc0_hat_mean": float(a_all.mean()), "auc0_hat_quartiles": np.quantile(a_all, [0.25, 0.5, 0.75]).tolist()}
    if cell.get("with_coverage"):
        res["coverage_counts"] = cov
        res["coverage"] = {k: v / M for k, v in cov.items()}
        res["coverage_wilson"] = {k: C.wilson(v, M) for k, v in cov.items()}
    return res


def _abs_cell(cell, spec, M, rng):
    at = C.store().abs(cell["n_pos"], cell["n_neg"])
    lv = C.LEV + C.LEV025
    cnt = {k: np.zeros(len(lv), np.int64) for k in ("p_abs_raw", "p_abs_cal")}
    done, chunk = 0, 4000
    while done < M:
        bsz = min(chunk, M - done)
        d = dgp.simulate_site(rng, bsz, cell["n_pos"], cell["n_neg"], spec)
        r = core.delong_paired(*d)                     # the same statistics as policies.site_statistics
        pa = core.abs_pvalue(r["auc_c"], r["se_c"], cell["tau"])[0]
        pc = at.calibrated(pa, cell["tau"])
        cnt["p_abs_raw"] += np.array([(pa <= l).sum() for l in lv])
        cnt["p_abs_cal"] += np.array([(pc <= l).sum() for l in lv])
        done += bsz
    return {"levels": lv, "counts": {k: v.tolist() for k, v in cnt.items()}}


def run(cell):
    path = os.path.join(C.out_dir(C.FOLDER[cell["exp"]]), cell["id"] + ".json")
    if os.path.exists(path):
        return "skip"
    M = C.n_rep(cell["M"])
    try:
        if cell["kind"] == "abs":
            spec = dgp.make_spec(cell["mech"], cell["tau"] + 0.05, -0.05, 0.5)
            assert abs(spec["auc_c"] - cell["tau"]) < 1e-9
        else:
            spec = dgp.make_spec(cell["mech"], cell["a0"], -C.MARGIN, cell["rho"])
            if cell["gap"] is not None:
                spec["rho_pos"] = cell["rho"] - cell["gap"]
    except ValueError as e:
        C.dump(path, {**cell, "M": M, "infeasible": str(e)})
        return "infeasible " + cell["id"]
    rng = np.random.default_rng(cell["seed"])
    t0 = time.time()
    res = _ni_cell(cell, spec, M, rng) if cell["kind"] == "ni" else _abs_cell(cell, spec, M, rng)
    C.dump(path, {**cell, "M": M, "smoke": C.SMOKE, "spec_auc_c": spec["auc_c"], "spec_auc_0": spec["auc_0"],
                  "spec_rho_pos": spec.get("rho_pos"), "spec_rho_neg": spec.get("rho_neg"), **res, "seconds": time.time() - t0})
    return f"{cell['exp']}/{cell['id']} {time.time() - t0:.0f}s"


if __name__ == "__main__":
    which = sys.argv[2:] or ["e7_1", "e7_2a", "e7_3a", "e7_4a"]
    cl = cells(which)
    cl.sort(key=lambda c: -c["M"] * (c["n_pos"] + c["n_neg"]))
    print(time.strftime("%H:%M:%S"), "start", which, len(cl), "cells", "smoke" if C.SMOKE else "definitive", flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 10) as pool:
        for i, msg in enumerate(pool.imap_unordered(run, cl)):
            if i % 25 == 0 or "infeasible" in msg:
                print(time.strftime("%H:%M:%S"), i, msg, flush=True)
    print(time.strftime("%H:%M:%S"), "E7 component DONE", which, len(cl), "cells", flush=True)
