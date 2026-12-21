"""E7.6: replay of the 24 main E4 scenarios (root 20261105), verification, extended frontier, bootstrap and
leave-one-scenario-out (protocol PU01-R1-E7 v1.0).

Usage: python3 -I run_e7_replay_e4.py <workers> replay      (verified replay; one JSON + one npz per scenario)
       python3 -I run_e7_replay_e4.py 1 bootstrap           (frontier, matched-risk contrasts, 2,000 resamples)
"""
import importlib.util, json, os, sys, time
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e7common as C  # noqa: E402
import e7scen  # noqa: E402

N_BOOT = 2000
PRIMARY = ("P5_cal_holm", "P2c_bonf_cal")
SECONDARY = ["P1_local", "P1c_local_cal", "P2_bonf", "P3_holm", "P5s_bb_holm"]


def _e4():
    spec = importlib.util.spec_from_file_location("run_e4_benchmark", os.path.join(C.METHOD, "run_e4_benchmark.py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


def main_scenarios(e4=None):
    e4 = e4 or _e4()
    sc = [s for s in e4.scenarios() if s["family"] in ("original", "new")]
    if os.environ.get("E7_SEED_ROOT"):                 # smoke test of the replay code on a non-evidence root
        sc = [{**s, "seed": [int(os.environ["E7_SEED_ROOT"]), s["seed"][1]]} for s in sc]
    return sc


def _maxdiff(a, b, path=""):
    """Largest absolute difference between two nested structures; key mismatches are reported as inf."""
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            return float("inf"), [f"{path}: keys {sorted(set(a) ^ set(b))}"]
        out, bad = 0.0, []
        for k in a:
            d, bb = _maxdiff(a[k], b[k], f"{path}/{k}")
            out = max(out, d); bad += bb
        return out, bad
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        if len(a) != len(b):
            return float("inf"), [f"{path}: length"]
        out, bad = 0.0, []
        for i, (x, y) in enumerate(zip(a, b)):
            d, bb = _maxdiff(x, y, f"{path}[{i}]")
            out = max(out, d); bad += bb
        return out, bad
    if a is None or b is None:
        return (0.0, []) if a is None and b is None else (float("inf"), [f"{path}: None"])
    if isinstance(a, str) or isinstance(b, str):
        return (0.0, []) if a == b else (float("inf"), [f"{path}: {a} vs {b}"])
    x, y = float(a), float(b)
    if np.isnan(x) or np.isnan(y):                    # a one-sided NaN is a mismatch
        return (0.0, []) if np.isnan(x) and np.isnan(y) else (float("inf"), [f"{path}: {x} vs {y}"])
    d = abs(x - y)
    return d, ([f"{path}: {x} vs {y}"] if d > 1e-12 else [])


def run(sc):
    odir = C.out_dir("e7_6_replay_e4")
    path = os.path.join(odir, sc["name"] + ".json")
    if os.path.exists(path):
        return "skip"
    M = C.n_rep(10000)
    t0 = time.time()
    sites, R, front, reasons, ext = e7scen.simulate_scenario(sc, sc["seed"], M, C.store(), with_frontier=True)
    rec = e7scen.e4_result(sc, M, sites, R, front, reasons)
    stored_path = os.environ.get("E7_REPLAY_REF") or C.P.legacy("05_POLICY_BENCHMARK", "e4_scenarios")
    stored = json.load(open(os.path.join(stored_path, sc["name"] + ".json")))
    ver = {}
    for sec in ("metrics", "frontier", "paired_vs_P5", "retention_reasons"):
        d, bad = _maxdiff(json.loads(json.dumps(rec[sec], default=float)), stored[sec], sec)
        ver[sec] = {"max_abs_diff": d, "n_mismatch": len(bad), "first_mismatches": bad[:5]}
    verified = all(v["n_mismatch"] == 0 for v in ver.values()) and stored["M"] == M and stored["seed"] == sc["seed"]
    delta = np.array(sc["delta"]); Bn = delta > 1e-12
    fr = {}
    for i, p in enumerate(e7scen.EXT_PROCS):
        for j, a in enumerate(e7scen.EXT_ALPHAS):
            fr[f"{p}@{a}"] = {"fwer": float(ext["err_any"][i, j].mean()),
                              "beneficial_rate": float(ext["n_ben"][i, j].mean() / Bn.sum()) if Bn.any() else None}
    np.savez_compressed(os.path.join(odir, sc["name"] + "_trials.npz"), err_any=ext["err_any"], n_ben=ext["n_ben"],
                        n_beneficial=int(Bn.sum()), procs=np.array(e7scen.EXT_PROCS), alphas=np.array(e7scen.EXT_ALPHAS))
    out = {"name": sc["name"], "family": sc["family"], "seed": sc["seed"], "M": M, "smoke": C.SMOKE, "verified": bool(verified),
           "ext_consistent": ext["consistent"], "verification": ver, "frontier_ext": fr, **e7scen.extended_result(sc, M, sites, R), "seconds": time.time() - t0}
    out["metrics_all"] = {k: {kk: vv for kk, vv in v.items()} for k, v in rec["metrics"].items()}
    out["retention_reasons"] = rec["retention_reasons"]
    C.dump(path, out)
    return f"{sc['name']} verified={verified} ext_consistent={ext['consistent']} {time.time() - t0:.0f}s"


# ----------------------------------------------------------------------------- frontier analysis
def matched(risk, ben, t):
    """Benefit interpolated along one procedure's frontier at risk t (points ordered by level); nan outside range."""
    i = np.searchsorted(risk, t, side="right") - 1
    if i < 0:
        return np.nan
    if i == len(risk) - 1:
        return float(ben[i]) if np.isclose(risk[i], t, rtol=0, atol=1e-15) else np.nan
    return float(ben[i] + (ben[i + 1] - ben[i]) * (t - risk[i]) / (risk[i + 1] - risk[i]))


def curves(fwer, ben, keep, has_b):
    """fwer, ben: (S, P, A). Risk = max over kept scenarios; benefit = mean over kept scenarios with beneficial sites."""
    risk = fwer[keep].max(axis=0)
    kb = keep & has_b
    return risk, ben[kb].mean(axis=0)


def contrasts(risk, benefit, procs):
    iP5 = procs.index("P5_cal_holm"); a05 = e7scen.EXT_ALPHAS.index(0.05)
    t_r1 = risk[iP5, a05]
    B = {t_name: {p: matched(risk[i], benefit[i], t) for i, p in enumerate(procs)} for t_name, t in (("t0.05", 0.05), ("t_P5", t_r1))}
    out = {"t_P5": float(t_r1)}
    for t_name, b in B.items():
        out[t_name] = {"benefit": b, "P5_minus": {p: b["P5_cal_holm"] - b[p] for p in procs if p != "P5_cal_holm"}}
    return out


def bootstrap():
    odir = C.out_dir("e7_6_replay_e4")
    scs = main_scenarios()
    fw, bn, nbs, F, Bn, hb, names, ok = [], [], [], [], [], [], [], []
    for sc in scs:
        z = np.load(os.path.join(odir, sc["name"] + "_trials.npz"))
        meta = json.load(open(os.path.join(odir, sc["name"] + ".json")))
        nb = int(z["n_beneficial"])
        F.append(z["err_any"].mean(axis=-1)); Bn.append(z["n_ben"].mean(axis=-1) / max(nb, 1))     # float64 point estimates
        fw.append(z["err_any"].astype(np.float32)); bn.append(z["n_ben"].astype(np.float32))           # integer-valued (exact)
        nbs.append(max(nb, 1)); hb.append(nb > 0); names.append(sc["name"]); ok.append(meta["verified"] and meta.get("ext_consistent", True))
    procs = list(e7scen.EXT_PROCS)
    keep_ver = np.array(ok)
    vnames = [n for n, k in zip(names, ok) if k]
    has_b = np.array(hb)
    S, P, A, M = len(fw), fw[0].shape[0], fw[0].shape[1], fw[0].shape[2]
    F, Bn = np.stack(F), np.stack(Bn)
    risk, benefit = curves(F, Bn, keep_ver, has_b)
    point = contrasts(risk, benefit, procs)
    # leave-one-scenario-out (point estimates)
    loso = {}
    for s in range(S):
        keep = keep_ver.copy(); keep[s] = False
        r, b = curves(F, Bn, keep, has_b)
        loso[names[s]] = contrasts(r, b, procs)
    # bootstrap of replicates within each scenario, paired across procedures and levels
    rng = np.random.default_rng([C.SEED, 6])
    nb_ = C.n_rep(N_BOOT)
    Fb = np.empty((nb_, S, P, A)); Bb = np.empty((nb_, S, P, A))
    for s in range(S):
        W = rng.multinomial(M, np.full(M, 1.0 / M), size=nb_).astype(np.float32)
        # integer-valued products and sums below 2^24 are exact in float32; divide in float64
        Fb[:, s] = (W @ fw[s].reshape(P * A, M).T).astype(np.float64).reshape(nb_, P, A) / M
        Bb[:, s] = (W @ bn[s].reshape(P * A, M).T).astype(np.float64).reshape(nb_, P, A) / (M * nbs[s])
    boot, rb, bb = [], [], []
    for b in range(nb_):
        r, be = curves(Fb[b], Bb[b], keep_ver, has_b)
        rb.append(r); bb.append(be); boot.append(contrasts(r, be, procs))
    rb, bb = np.stack(rb), np.stack(bb)

    def ci(get):
        v = np.array([get(x) for x in boot], float)
        v = v[~np.isnan(v)]
        return [float(np.quantile(v, 0.025)), float(np.quantile(v, 0.975)), int(len(v))] if len(v) else [None, None, 0]
    res = {"scenarios": names, "verified": dict(zip(names, map(bool, ok))), "procedures": procs, "alphas": e7scen.EXT_ALPHAS,
           "n_boot": nb_, "smoke": C.SMOKE, "risk": risk.tolist(), "benefit": benefit.tolist(), "point": point,
           "worst_scenario": {p: [vnames[int(np.argmax(F[keep_ver][:, i, j]))] for j in range(A)] for i, p in enumerate(procs)}}
    res["ci"] = {t: {p: ci(lambda x, t=t, p=p: x[t]["P5_minus"][p]) for p in procs if p != "P5_cal_holm"} for t in ("t0.05", "t_P5")}
    res["ci_benefit"] = {t: {p: ci(lambda x, t=t, p=p: x[t]["benefit"][p]) for p in procs} for t in ("t0.05", "t_P5")}
    res["risk_ci95"] = np.quantile(rb, [0.025, 0.975], axis=0).tolist()
    res["benefit_ci95"] = np.quantile(bb, [0.025, 0.975], axis=0).tolist()
    res["loso"] = {t: {p: {"min": float(np.nanmin([loso[n][t]["P5_minus"][p] for n in names])),
                           "max": float(np.nanmax([loso[n][t]["P5_minus"][p] for n in names])),
                           "without_D6": loso["D6_high_corr_high_auroc"][t]["P5_minus"][p],
                           "n_undefined": int(np.sum(np.isnan([loso[n][t]["P5_minus"][p] for n in names])))}
                       for p in procs if p != "P5_cal_holm"} for t in ("t0.05", "t_P5")}
    res["loso_full"] = loso
    C.dump(os.path.join(odir, "frontier_bootstrap.json"), res)
    print(json.dumps({"point": point, "ci": res["ci"], "loso": res["loso"]}, indent=1, default=float)[:4000])


if __name__ == "__main__":
    mode = sys.argv[2] if len(sys.argv) > 2 else "replay"
    if mode == "replay":
        sc = main_scenarios()
        print(time.strftime("%H:%M:%S"), "start E7.6 replay", len(sc), "scenarios", "smoke" if C.SMOKE else "definitive", flush=True)
        with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 10) as pool:
            for i, msg in enumerate(pool.imap_unordered(run, sc)):
                print(time.strftime("%H:%M:%S"), i, msg, flush=True)
        print(time.strftime("%H:%M:%S"), "E7.6 replay DONE", flush=True)
    else:
        t0 = time.time()
        bootstrap()
        print(time.strftime("%H:%M:%S"), f"E7.6 bootstrap DONE {time.time() - t0:.0f}s", flush=True)
