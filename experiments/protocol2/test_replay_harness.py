"""Pre-freeze test of the E7.6/E7.7 replay code (protocol PU01-R1-E7 v1.0, development tests; not evidence).

Runs the ORIGINAL run_e4_benchmark.run and run_e3_family.run on seed root 99 with M = 400 into a scratch folder, so that
the replay drivers can then be checked against them (E7_REPLAY_REF) without touching the evidence streams.
Usage: python3 -I test_replay_harness.py <scratch_dir>
"""
import importlib.util, os, sys
from multiprocessing import Pool

METHOD = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "protocol1")
SCR = sys.argv[1] if __name__ == "__main__" else os.environ["E7_HARNESS_DIR"]
os.environ["E7_HARNESS_DIR"] = SCR


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(METHOD, name + ".py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


CHUNK = int(os.environ.get("E7_CHUNK", 2000))       # use the same E7_CHUNK as the replay run under test


def run_e4(sc):
    e4 = _load("run_e4_benchmark")
    e4.M, e4.OUT, e4.CHUNK = 400, os.path.join(SCR, "e4ref"), CHUNK
    os.makedirs(e4.OUT, exist_ok=True)
    return e4.run(sc)


def run_e3(cell):
    e3 = _load("run_e3_family")
    e3.M, e3.OUT, e3.CHUNK = 400, os.path.join(SCR, "e3ref"), CHUNK
    os.makedirs(e3.OUT, exist_ok=True)
    return e3.run(cell)


if __name__ == "__main__":
    e4, e3 = _load("run_e4_benchmark"), _load("run_e3_family")
    sc = [{**s, "seed": [99, s["seed"][1]]} for s in e4.scenarios() if s["family"] in ("original", "new")]
    cl = [{**c, "seed": [99, c["seed"][1]]} for c in e3.cells()
          if c["block"] == "a_original_grid" and c["config"] in ("one_boundary_rest_ok", "several_boundary")]
    with Pool(10) as pool:
        print(sum(1 for _ in pool.imap_unordered(run_e4, sc)), "E4 reference scenarios")
        print(sum(1 for _ in pool.imap_unordered(run_e3, cl)), "E3 reference cells")
