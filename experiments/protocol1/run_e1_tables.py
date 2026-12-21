"""E1 (protocol §3): calibration tables under the calibration family M0. Seed root 20261102. Resumable."""
import os, sys, time
from multiprocessing import Pool
from sitecal import calib
from sitecal import paths as P
OUT = P.outdir("04_STATISTICAL_METHOD", "tables")
SEED, M = 20261102, 50000
DESIGNS = [(15, 32), (15, 45), (17, 76), (20, 20), (20, 60), (25, 75), (30, 90), (33, 56), (35, 105), (40, 120), (45, 135), (48, 56), (50, 150)]
TAUS = [0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90]

def job(j):
    kind, n_pos, n_neg, margin = j
    key = calib.design_key(n_pos, n_neg)
    path = os.path.join(OUT, f"ni_{key}_d{int(round(margin*1000)):03d}.npz" if kind == "ni" else f"abs_{key}.npz")
    if os.path.exists(path):
        return f"skip {os.path.basename(path)}"
    t0 = time.time()
    if kind == "ni":
        calib.build_ni_table(n_pos, n_neg, margin, M, SEED, path + ".tmp.npz")
    else:
        calib.build_abs_table(n_pos, n_neg, TAUS, M, SEED, path + ".tmp.npz")
    os.replace(path + ".tmp.npz", path)
    return f"{os.path.basename(path)} {time.time()-t0:.0f}s"

if __name__ == "__main__":
    jobs = [("ni", a, b, 0.05) for a, b in DESIGNS] + [("ni", 15, 45, d) for d in (0.02, 0.08, 0.12)] + [("abs", a, b, 0.0) for a, b in DESIGNS]
    jobs.sort(key=lambda j: -(j[1] + j[2]) * (5 if j[0] == "ni" else 1))   # largest first
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 10) as pool:
        for msg in pool.imap_unordered(job, jobs):
            print(time.strftime("%H:%M:%S"), msg, flush=True)
    print("E1 DONE", flush=True)
