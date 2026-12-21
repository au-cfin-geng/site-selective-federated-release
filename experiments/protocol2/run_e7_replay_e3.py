"""E7.7: replay of the 24 power cells of E3(a) (root 20261104), verification and paired power differences
(protocol PU01-R1-E7 v1.0).

Usage: python3 -I run_e7_replay_e3.py <workers>
"""
import importlib.util, json, os, sys, time
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e7common as C  # noqa: E402
from sitecal import federation, policies  # noqa: E402

PAIRS = [("P5_cal_holm", "P4_holm_025"), ("P5_cal_holm", "P2c_bonf_cal"), ("P5s_bb_holm", "P4_holm_025")]
_E3 = None


def _e3():
    global _E3
    if _E3 is None:
        spec = importlib.util.spec_from_file_location("run_e3_family", os.path.join(C.METHOD, "run_e3_family.py"))
        _E3 = importlib.util.module_from_spec(spec); spec.loader.exec_module(_E3)
    return _E3


def power_cells(e3=None):
    e3 = e3 or _e3()
    cl = [c for c in e3.cells() if c["block"] == "a_original_grid" and c["config"] in ("one_boundary_rest_ok", "several_boundary")]
    if os.environ.get("E7_SEED_ROOT"):                 # smoke test of the replay code on a non-evidence root
        cl = [{**c, "seed": [int(os.environ["E7_SEED_ROOT"]), c["seed"][1]]} for c in cl]
    return cl


def run(cell):
    e3 = _e3()
    odir = C.out_dir("e7_7_replay_e3")
    path = os.path.join(odir, cell["id"].replace("|", "__") + ".json")
    if os.path.exists(path):
        return "skip"
    M = C.n_rep(e3.M)
    store = C.store()
    K = cell["K"]; dl = e3.deltas_for(cell["config"], K)
    sites = []
    for k in range(K):
        n_pos = 0 if (cell["config"] == "nonestimable_excluded" and k == 0) else cell["n_pos"]
        sites.append(federation.site_spec(n_pos, cell["n_neg"], cell["mech"], cell["a0"], dl[k], cell["rho"], e3.MARGIN, None))
    truth_unacc = np.array([(s["delta"] <= -e3.MARGIN + 1e-12) and policies.screen(s["n_pos"], s["n_neg"]) == "ELIGIBLE" for s in sites])
    truth_acc = np.array([s["delta"] > 1e-12 for s in sites])
    rng = np.random.default_rng(cell["seed"])
    acc, per = {}, {}
    chunk = int(os.environ.get("E7_CHUNK", e3.CHUNK))  # E7_CHUNK: development tests of the multi-chunk path only
    done, t0 = 0, time.time()
    while done < M:                                   # identical to run_e3_family.run
        bsz = min(chunk, M - done)
        pol, stl, elig = federation.simulate(rng, sites, bsz, e3.MARGIN, store, taus=())
        for name, rel in pol.items():
            a = acc.setdefault(name, {"fwer": 0, "power_sum": 0.0, "adopt_sum": 0.0})
            a["fwer"] += int((rel & truth_unacc[None, :]).any(axis=1).sum())
            if truth_acc.any():
                a["power_sum"] += float(rel[:, truth_acc].mean(axis=1).sum())
            a["adopt_sum"] += float(rel.mean(axis=1).sum())
            per.setdefault(name, []).append(rel[:, truth_acc].mean(axis=1))
        done += bsz
    stored_dir = os.environ.get("E7_REPLAY_REF") or C.P.legacy("06_ROBUSTNESS_VALIDATION", "e3_cells")
    stored = json.load(open(os.path.join(stored_dir, cell["id"].replace("|", "__") + ".json")))
    diffs = {}
    for name, a in acc.items():
        s = stored["policies"][name]
        dd = [abs(a["fwer"] / M - s["fwer"]), abs(a["power_sum"] / M - s["power"]), abs(a["adopt_sum"] / M - s["adoption"])]
        diffs[name] = float("inf") if any(np.isnan(dd)) else max(dd)   # a NaN on either side is a mismatch
    verified = set(acc) == set(stored["policies"]) and max(diffs.values()) <= 1e-12 and stored["M"] == M and stored["seed"] == cell["seed"]
    per = {k: np.concatenate(v) for k, v in per.items()}
    out = {**cell, "M": M, "smoke": C.SMOKE, "verified": bool(verified), "max_abs_diff": diffs,
           "power": {k: float(v.mean()) for k, v in per.items()}, "paired": {}}
    for x, y in PAIRS:
        d = per[x] - per[y]
        out["paired"][f"{x}-{y}"] = {"mean": float(d.mean()), "se": float(d.std(ddof=1) / np.sqrt(M))}
    out["seconds"] = time.time() - t0
    C.dump(path, out)
    return f"{cell['id']} verified={verified} {time.time() - t0:.0f}s"


if __name__ == "__main__":
    cl = power_cells()
    print(time.strftime("%H:%M:%S"), "start E7.7 replay", len(cl), "cells", "smoke" if C.SMOKE else "definitive", flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 10) as pool:
        for i, msg in enumerate(pool.imap_unordered(run, cl)):
            print(time.strftime("%H:%M:%S"), i, msg, flush=True)
    print(time.strftime("%H:%M:%S"), "E7.7 replay DONE", len(cl), "cells", flush=True)
