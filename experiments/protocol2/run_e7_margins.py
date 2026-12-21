"""E7.8: margin-specific calibration and critical margins of the calibrated rule (protocol PU01-R1-E7 v1.0).

Tables at margins other than 0.05 are built only at the four grid nodes that bracket each site's nuisance estimate;
NITable.plugin reads no other node, so the calibrated p-value equals the one from a full-grid table.
Inputs are the site-level statistics of the two federations (no patient-level data are read). The PI-CAI statistics are not
redistributed (docs/PICAI_INPUTS.md); without them only the Fed-Heart-Disease federation is computed.
Usage: python3 -I run_e7_margins.py <workers>
"""
import json, os, sys, time, warnings
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e7common as C  # noqa: E402
from sitecal import calib, core, policies  # noqa: E402

M_TAB = 50000
DELTAS = [round(0.005 * i, 3) for i in range(1, 21)]


def sites():
    if C.P.have_picai("original_cohort/e6_picai_aggregate.json"):
        x = json.load(open(C.P.legacy("07_CLINICAL_VALIDATION", "picai_aggregate", "e6_picai_aggregate.json")))
    else:
        C.P.skip_picai("E7.8 for the PI-CAI federation", "original_cohort/e6_picai_aggregate.json")
        x = {"sites": []}
    h = json.load(open(C.P.legacy("07_CLINICAL_VALIDATION", "fed_heart_disease", "results", "e5_heart_main.json")))
    out = []
    for s in x["sites"]:
        out.append({"federation": "PI-CAI", "site": s["site"], "n_pos": s["n_pos"], "n_neg": s["n_neg"], "a_hat": s["auc_incumbent"],
                    "r_hat": s["rho_hat_pooled_within_class"], "delta_hat": s["delta"], "se": s["se_delta"], "p_cal_archived": s["p_cal"]})
    for s in h["sites"]:
        if s["screen"] == "ELIGIBLE":
            out.append({"federation": "Fed-Heart-Disease", "site": s["site"], "n_pos": s["n_pos"], "n_neg": s["n_neg"], "a_hat": s["auc_incumbent"],
                        "r_hat": s["rho_hat"], "delta_hat": s["delta"], "se": s["se_delta"], "p_cal_archived": s["p_cal"]})
    return out


def nodes(a_hat, r_hat):
    """The four grid nodes used by NITable.plugin (same index arithmetic)."""
    ga, gr = calib.GRID_A, calib.GRID_R
    a = np.clip(a_hat, ga[0], ga[-1]); r = np.clip(r_hat, gr[0], gr[-1])
    i = int(np.clip(np.searchsorted(ga, a, side="right") - 1, 0, len(ga) - 2))
    j = int(np.clip(np.searchsorted(gr, r, side="right") - 1, 0, len(gr) - 2))
    return [(i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)]


def jobs():
    out = []
    for s in sites():
        for dl in DELTAS:
            if dl == 0.05:
                continue
            for (ia, ir) in nodes(s["a_hat"], s["r_hat"]):
                out.append({"n_pos": s["n_pos"], "n_neg": s["n_neg"], "delta": dl, "ia": ia, "ir": ir,
                            "seed": [C.SEED, 8, s["n_pos"], s["n_neg"], ia, ir, int(round(1e4 * dl))]})
    return out


def node_path(j):
    return os.path.join(C.out_dir("e7_8_margins/nodes"), f"{j['n_pos']}x{j['n_neg']}_d{int(round(1e4 * j['delta'])):04d}_a{j['ia']}_r{j['ir']}.json")


def build(j):
    path = node_path(j)
    if os.path.exists(path):
        return "skip"
    M = C.n_rep(M_TAB)
    t0 = time.time()
    rng = np.random.default_rng(j["seed"])
    p = np.sort(calib.null_pvalues(rng, j["n_pos"], j["n_neg"], float(calib.GRID_A[j["ia"]]), float(calib.GRID_R[j["ir"]]), j["delta"], M))
    counts = np.searchsorted(p, calib.U_GRID, side="right")
    C.dump(path, {**j, "M": M, "smoke": C.SMOKE, "counts": counts.tolist(), "seconds": time.time() - t0})
    return f"{os.path.basename(path)} {time.time() - t0:.0f}s"


def table(n_pos, n_neg, dl):
    """NITable at margin dl: the frozen E1 table at 0.05; otherwise the E7 nodes (unbuilt nodes are -1 and give NaN)."""
    if dl == 0.05:
        return C.store().ni(n_pos, n_neg, 0.05)
    counts = -np.ones((len(calib.GRID_A), len(calib.GRID_R), len(calib.U_GRID)), np.int64)
    Ms = set()
    for f in os.listdir(C.out_dir("e7_8_margins/nodes")):
        if f.startswith(f"{n_pos}x{n_neg}_d{int(round(1e4 * dl)):04d}_"):
            z = json.load(open(os.path.join(C.out_dir("e7_8_margins/nodes"), f)))
            counts[z["ia"], z["ir"]] = z["counts"]; Ms.add(z["M"])
    assert len(Ms) == 1, (n_pos, n_neg, dl, Ms)
    path = os.path.join(C.out_dir("e7_8_margins/tables"), f"ni_{n_pos}x{n_neg}_d{int(round(1e4 * dl)):04d}_nodes.npz")
    np.savez_compressed(path, counts=counts, M=Ms.pop(), grid_a=calib.GRID_A, grid_r=calib.GRID_R, u_grid=calib.U_GRID,
                        n_pos=n_pos, n_neg=n_neg, margin=dl, seed=C.SEED)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return calib.NITable(path)


def critical(path_rel):
    """(delta_{j-1}, delta_j] at which the decision first becomes release, and whether the path is monotone."""
    first = next((k for k, v in enumerate(path_rel) if v), None)
    mono = first is None or all(path_rel[first:])
    if first is None:
        return {"interval": None, "note": "not released at any margin on the grid", "monotone": True}
    lo = DELTAS[first - 1] if first > 0 else 0.0
    return {"interval": [lo, DELTAS[first]], "monotone": bool(mono)}


def analyse():
    S = sites()
    out = {"deltas": DELTAS, "sites": S, "check_delta_0.05": {}, "by_federation": {}}
    for fed in [f for f in ("PI-CAI", "Fed-Heart-Disease") if any(s["federation"] == f for s in S)]:
        ss = [s for s in S if s["federation"] == fed]
        rows = []
        for dl in DELTAS:
            p_raw = np.array([core.ni_pvalue(s["delta_hat"], s["se"], dl)[0] for s in ss])
            p_cal = np.array([float(table(s["n_pos"], s["n_neg"], dl).plugin(np.array([p_raw[i]]), s["a_hat"], s["r_hat"], upper=True)[0])
                              for i, s in enumerate(ss)])
            assert np.all(np.isfinite(p_cal)), (fed, dl, p_cal)
            inside = np.array([bool(calib.inside_envelope(s["a_hat"], s["r_hat"])) for s in ss])
            valid = inside[None, :]
            rows.append({"delta": dl, "p_raw": p_raw.tolist(), "p_cal": p_cal.tolist(),
                         "P5_cal_holm": policies.holm(p_cal[None, :], C.ALPHA, valid)[0].tolist(),
                         "P1c_local_cal": (inside & (p_cal <= C.ALPHA)).tolist(),
                         "P2c_bonf_cal": (inside & (p_cal <= C.ALPHA / inside.sum())).tolist(),
                         "P4_holm_025_raw": policies.holm(p_raw[None, :], 0.025, np.ones((1, len(ss)), bool))[0].tolist()})
            if dl == 0.05:
                for i, s in enumerate(ss):
                    out["check_delta_0.05"][s["site"]] = {"recomputed": p_cal[i], "archived": s["p_cal_archived"],
                                                          "equal": bool(abs(p_cal[i] - s["p_cal_archived"]) <= 1e-12)}
        crit = {}
        for pol in ("P5_cal_holm", "P1c_local_cal", "P2c_bonf_cal", "P4_holm_025_raw"):
            crit[pol] = {s["site"]: critical([r[pol][i] for r in rows]) for i, s in enumerate(ss)}
        out["by_federation"][fed] = {"sites": [s["site"] for s in ss], "path": rows, "critical_margin": crit}
    C.dump(os.path.join(C.out_dir("e7_8_margins"), "e7_8_critical_margins.json"), out)
    print(json.dumps({f: v["critical_margin"] for f, v in out["by_federation"].items()}, indent=1))
    print(json.dumps(out["check_delta_0.05"], indent=1))


if __name__ == "__main__":
    jl = jobs()
    print(time.strftime("%H:%M:%S"), "start E7.8", len(jl), "node tables", "smoke" if C.SMOKE else "definitive", flush=True)
    jl.sort(key=lambda j: -(j["n_pos"] + j["n_neg"]))
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 10) as pool:
        for i, msg in enumerate(pool.imap_unordered(build, jl)):
            if i % 25 == 0:
                print(time.strftime("%H:%M:%S"), i, msg, flush=True)
    analyse()
    print(time.strftime("%H:%M:%S"), "E7.8 DONE", flush=True)
