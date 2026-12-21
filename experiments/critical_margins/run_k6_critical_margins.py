"""Critical margins of calibrated Holm for the PI-CAI original cohort AND the
post hoc complete reserve, so that Table 4 reports the quantity for the procedure the paper recommends.

Method identical to E7.8 (04_STATISTICAL_METHOD/e7/run_e7_margins.py; protocol PU01-R1-E7 v1.0): at each margin delta,
the calibrated p-value is the plug-in F+ read from a margin-specific null table, built (50,000 replicates, binormal model,
candidate at the margin) only at the four (A0, rho) grid nodes that bracket the site's estimates -- NITable.plugin reads no
other node, so this equals a full-grid table. Same seed formula as E7.8, so nodes at the E7.8 margins reproduce the
archived E7.8 nodes exactly (checked below). Holm's procedure is applied to both tested sites at the same margin.

Critical margin of a site: the smallest delta on the grid at which calibrated Holm releases the site, with release at every
larger grid margin. Coarse grid 0.005, 0.010, ..., 0.100 (as E7.8), then 0.001 steps inside the bracketing interval.
Inputs: PI-CAI site-level statistics only (data/picai_aggregates/complete_reserve/full_reserve_aggregate.json), which are not
redistributed (docs/PICAI_INPUTS.md); without them the step is skipped.
Usage: python3 -I run_k6_critical_margins.py <workers>
"""
import json, os, sys, time, warnings
from multiprocessing import Pool
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); METHOD = os.path.dirname(HERE); ROOT = os.path.dirname(METHOD)
from sitecal import calib, core, policies  # noqa: E402
from sitecal import paths as P  # noqa: E402

SEED, M_TAB, ALPHA = 20261201, 50000, 0.05                      # E7 seed root and table size
OUT = P.legacy("16_CLINICAL_AI_SPRINT", "k6_critical_margins")
NODES = os.path.join(OUT, "nodes")
E78_NODES = P.legacy("12_E7_POST_REVIEW", "e7_8_margins", "nodes")
COARSE = [round(0.005 * i, 3) for i in range(1, 21)]
POLICIES = ("P5_cal_holm", "P1c_local_cal", "P2c_bonf_cal", "P4_holm_025_raw", "P3_holm_raw")


def cohorts():
    x = json.load(open(P.legacy("07_CLINICAL_VALIDATION", "picai_full_reserve", "aggregate", "full_reserve_aggregate.json")))
    pick = lambda s: {"site": s["site"], "n_pos": s["n_pos"], "n_neg": s["n_neg"], "a_hat": s["auc_incumbent"],
                      "r_hat": s["rho_hat_pooled_within_class"], "delta_hat": s["delta"], "se": s["se_delta"], "p_cal_archived": s["p_cal"]}
    return {"original_140": [pick(x["historical_140_recomputed"][k]) for k in ("RUMC", "PCNN")],
            "complete_203": [pick(x["sites"][k]) for k in ("RUMC", "PCNN")]}


def nodes(a_hat, r_hat):
    ga, gr = calib.GRID_A, calib.GRID_R
    a = np.clip(a_hat, ga[0], ga[-1]); r = np.clip(r_hat, gr[0], gr[-1])
    i = int(np.clip(np.searchsorted(ga, a, side="right") - 1, 0, len(ga) - 2))
    j = int(np.clip(np.searchsorted(gr, r, side="right") - 1, 0, len(gr) - 2))
    return [(i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)]


def name(n_pos, n_neg, dl, ia, ir):
    return f"{n_pos}x{n_neg}_d{int(round(1e4 * dl)):04d}_a{ia}_r{ir}.json"


def build(j):
    path = os.path.join(NODES, name(j["n_pos"], j["n_neg"], j["delta"], j["ia"], j["ir"]))
    if os.path.exists(path):
        return "skip"
    t0 = time.time()
    rng = np.random.default_rng([SEED, 8, j["n_pos"], j["n_neg"], j["ia"], j["ir"], int(round(1e4 * j["delta"]))])
    p = np.sort(calib.null_pvalues(rng, j["n_pos"], j["n_neg"], float(calib.GRID_A[j["ia"]]), float(calib.GRID_R[j["ir"]]), j["delta"], M_TAB))
    counts = np.searchsorted(p, calib.U_GRID, side="right")
    tmp = path + ".tmp"
    json.dump({**j, "M": M_TAB, "counts": counts.tolist(), "seconds": time.time() - t0}, open(tmp, "w"))
    os.replace(tmp, path)
    return f"{os.path.basename(path)} {time.time() - t0:.0f}s"


def jobs(deltas_by_cohort):
    out, seen = [], set()
    for coh, ss in cohorts().items():
        for s in ss:
            for dl in deltas_by_cohort[coh]:
                if abs(dl - 0.05) < 1e-12:
                    continue
                for (ia, ir) in nodes(s["a_hat"], s["r_hat"]):
                    k = (s["n_pos"], s["n_neg"], round(dl, 4), ia, ir)
                    if k not in seen:
                        seen.add(k); out.append({"n_pos": s["n_pos"], "n_neg": s["n_neg"], "delta": round(dl, 4), "ia": ia, "ir": ir})
    return out


_TABLES = {}
def table(n_pos, n_neg, dl):
    key = (n_pos, n_neg, round(dl, 4))
    if key in _TABLES:
        return _TABLES[key]
    if abs(dl - 0.05) < 1e-12:
        t = calib.NITable(os.path.join(P.legacy("04_STATISTICAL_METHOD", "tables"), f"ni_{n_pos}x{n_neg}_d050.npz"))
    else:
        counts = -np.ones((len(calib.GRID_A), len(calib.GRID_R), len(calib.U_GRID)), np.int64)
        pref = f"{n_pos}x{n_neg}_d{int(round(1e4 * dl)):04d}_"
        for f in os.listdir(NODES):
            if f.startswith(pref) and f.endswith(".json"):
                z = json.load(open(os.path.join(NODES, f))); counts[z["ia"], z["ir"]] = z["counts"]
        path = os.path.join(OUT, "tables", f"ni_{n_pos}x{n_neg}_d{int(round(1e4 * dl)):04d}_nodes.npz")
        np.savez_compressed(path, counts=counts, M=M_TAB, grid_a=calib.GRID_A, grid_r=calib.GRID_R, u_grid=calib.U_GRID,
                            n_pos=n_pos, n_neg=n_neg, margin=dl, seed=SEED)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            t = calib.NITable(path)
    _TABLES[key] = t
    return t


def decisions(ss, dl):
    p_raw = np.array([core.ni_pvalue(s["delta_hat"], s["se"], dl)[0] for s in ss])
    p_cal = np.array([float(table(s["n_pos"], s["n_neg"], dl).plugin(np.array([p_raw[i]]), s["a_hat"], s["r_hat"], upper=True)[0]) for i, s in enumerate(ss)])
    p_hat = np.array([float(table(s["n_pos"], s["n_neg"], dl).plugin(np.array([p_raw[i]]), s["a_hat"], s["r_hat"], upper=False)[0]) for i, s in enumerate(ss)])
    assert np.all(np.isfinite(p_cal)), (dl, p_cal)
    inside = np.array([bool(calib.inside_envelope(s["a_hat"], s["r_hat"])) for s in ss]); valid = inside[None, :]
    allv = np.ones((1, len(ss)), bool)
    return {"delta": dl, "p_raw": p_raw.tolist(), "p_cal": p_cal.tolist(), "p_cal_Fhat": p_hat.tolist(),
            "P5_cal_holm": policies.holm(p_cal[None, :], ALPHA, valid)[0].tolist(),
            "P5_cal_holm_Fhat": policies.holm(p_hat[None, :], ALPHA, valid)[0].tolist(),
            "P1c_local_cal": (inside & (p_cal <= ALPHA)).tolist(),
            "P2c_bonf_cal": (inside & (p_cal <= ALPHA / inside.sum())).tolist(),
            "P4_holm_025_raw": policies.holm(p_raw[None, :], 0.025, allv)[0].tolist(),
            "P3_holm_raw": policies.holm(p_raw[None, :], ALPHA, allv)[0].tolist()}


def critical(rows, pol, i):
    """Smallest grid margin from which the site is released at every larger grid margin; monotone flag."""
    path = [r[pol][i] for r in rows]; ds = [r["delta"] for r in rows]
    if not path[-1]:
        return {"critical": None, "note": "not released at the largest margin"}
    k = len(path) - 1
    while k > 0 and path[k - 1]:
        k -= 1
    return {"critical": ds[k], "interval": [ds[k - 1] if k > 0 else 0.0, ds[k]], "monotone": all(not v for v in path[:k])}


def analyse(deltas_by_cohort):
    res = {}
    for coh, ss in cohorts().items():
        rows = [decisions(ss, dl) for dl in sorted(deltas_by_cohort[coh])]
        crit = {pol: {s["site"]: critical(rows, pol, i) for i, s in enumerate(ss)} for pol in POLICIES + ("P5_cal_holm_Fhat",)}
        chk = {s["site"]: {"recomputed": float(table(s["n_pos"], s["n_neg"], 0.05).plugin(np.array([core.ni_pvalue(s["delta_hat"], s["se"], 0.05)[0]]), s["a_hat"], s["r_hat"])[0]),
                           "archived": s["p_cal_archived"]} for s in ss}
        res[coh] = {"sites": ss, "path": rows, "critical_margin": crit, "check_delta_0.05": chk}
    return res


def refine(res):
    """0.001-step margins inside every calibrated-Holm bracketing interval (both sites of the cohort are evaluated)."""
    out = {}
    for coh, r in res.items():
        extra = set()
        for site, c in r["critical_margin"]["P5_cal_holm"].items():
            if c.get("critical") is not None:
                lo, hi = c["interval"]
                extra |= {round(lo + 0.001 * k, 3) for k in range(1, 5) if lo + 0.001 * k < hi - 1e-9}
        out[coh] = sorted(set(COARSE) | extra)
    return out


if __name__ == "__main__":
    if not P.have_picai("complete_reserve/full_reserve_aggregate.json"):
        P.skip_picai("critical margins of the calibrated procedures (PI-CAI)", "complete_reserve/full_reserve_aggregate.json")
        sys.exit(0)
    os.makedirs(NODES, exist_ok=True); os.makedirs(os.path.join(OUT, "tables"), exist_ok=True)
    W = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    t0 = time.time()
    coarse = {c: list(COARSE) for c in cohorts()}
    for stage, dsets in (("coarse", coarse), ("refined", None)):
        if dsets is None:
            _TABLES.clear(); dsets = refine(analyse(coarse))
        jl = jobs(dsets); jl.sort(key=lambda j: -(j["n_pos"] + j["n_neg"]))
        print(time.strftime("%H:%M:%S"), stage, len(jl), "node tables", flush=True)
        with Pool(W) as pool:
            for i, msg in enumerate(pool.imap_unordered(build, jl)):
                if i % 40 == 0:
                    print(time.strftime("%H:%M:%S"), i, msg, flush=True)
    _TABLES.clear()
    res = analyse(dsets)
    # reproducibility: nodes at E7.8 margins must equal the archived E7.8 nodes bit for bit
    same = diff = 0
    for f in sorted(os.listdir(NODES)):
        g = os.path.join(E78_NODES, f)
        if os.path.exists(g):
            a, b = json.load(open(os.path.join(NODES, f)))["counts"], json.load(open(g))["counts"]
            same += a == b; diff += a != b
    res["reproduces_E7_8_nodes"] = {"identical": same, "different": diff}
    res["deltas"] = dsets; res["M_per_node"] = M_TAB; res["seed_root"] = SEED; res["seconds"] = time.time() - t0
    json.dump(res, open(os.path.join(OUT, "k6_critical_margins.json"), "w"), indent=1, default=float)
    print(json.dumps({c: {"P5_cal_holm": res[c]["critical_margin"]["P5_cal_holm"], "P5_Fhat": res[c]["critical_margin"]["P5_cal_holm_Fhat"],
                          "P4_raw_025": res[c]["critical_margin"]["P4_holm_025_raw"], "check": res[c]["check_delta_0.05"]} for c in ("original_140", "complete_203")}, indent=1))
    print("E7.8 node reproduction:", res["reproduces_E7_8_nodes"], f"{time.time() - t0:.0f}s")
