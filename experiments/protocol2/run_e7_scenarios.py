"""E7.5: misspecified replicates of the E4 scenarios that contain true nulls at the margin (protocol PU01-R1-E7 v1.0).

Usage: python3 -I run_e7_scenarios.py <workers>
"""
import importlib.util, os, sys, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e7common as C  # noqa: E402
import e7scen  # noqa: E402

BASES = ["D6_high_corr_high_auroc", "D8_picai_like_1", "D9_heart_like_1"]
MECHS = ["crossing_roc", "ties_round20", "uneq_var_b0.6", "class_rho_pos_low", "mixture_casemix"]
M = 10000


def _e4():
    spec = importlib.util.spec_from_file_location("run_e4_benchmark", os.path.join(C.METHOD, "run_e4_benchmark.py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


def scenarios():
    base = {s["name"]: s for s in _e4().scenarios()}
    out = []
    for si, name in enumerate(BASES):
        for gi, mech in enumerate(MECHS):
            b = {k: v for k, v in base[name].items() if k != "seed"}
            out.append({**b, "name": f"{name}__{mech}", "base": name, "mech": mech, "family": "e7_misspecified", "seed": [C.SEED, 5, si, gi]})
    return out


def run(sc):
    path = os.path.join(C.out_dir("e7_5_scenarios"), sc["name"] + ".json")
    if os.path.exists(path):
        return "skip"
    m = C.n_rep(M)
    t0 = time.time()
    sites, R, front, reasons, _ = e7scen.simulate_scenario(sc, sc["seed"], m, C.store(), with_frontier=False)
    res = {**sc, "M": m, "smoke": C.SMOKE, "auc_c": [s["auc_c"] for s in sites]}
    res.update(e7scen.e4_result(sc, m, sites, R, front, reasons))
    res.update(e7scen.extended_result(sc, m, sites, R))
    res["seconds"] = time.time() - t0
    C.dump(path, res)
    return f"{sc['name']} {time.time() - t0:.0f}s"


if __name__ == "__main__":
    sc = scenarios()
    print(time.strftime("%H:%M:%S"), "start E7.5", len(sc), "scenarios", "smoke" if C.SMOKE else "definitive", flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 10) as pool:
        for i, msg in enumerate(pool.imap_unordered(run, sc)):
            print(time.strftime("%H:%M:%S"), i, msg, flush=True)
    print(time.strftime("%H:%M:%S"), "E7.5 DONE", len(sc), "scenarios", flush=True)
