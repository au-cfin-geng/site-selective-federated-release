"""Calibration tables for the full-reserve RUMC design (32 positives, 76 negatives).

Uses the unchanged E1 builder (sitecal.calib.build_ni_table / build_abs_table), the E1 seed root 20261102, M = 50,000,
margin 0.05 and the E1 tau grid. The tables depend only on the design counts, which come from the manifest audit;
no prediction or image is read. PCNN (15, 32) keeps its existing E1 table. ZGT (11, 37) fails the unchanged evidence
screen (fewer than 15 cases in the smaller class), so no table is built for it.
Usage: python3 -I build_full_reserve_tables.py
"""
import os, sys, time
from sitecal import calib  # noqa: E402
from sitecal import paths as P  # noqa: E402

OUT = P.outdir("04_STATISTICAL_METHOD", "tables")
SEED, M = 20261102, 50000                       # identical to run_e1_tables.py
TAUS = [0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90]
N_POS, N_NEG, MARGIN = 32, 76, 0.05

for kind in ("abs", "ni"):
    key = calib.design_key(N_POS, N_NEG)
    path = os.path.join(OUT, f"ni_{key}_d{int(round(MARGIN*1000)):03d}.npz" if kind == "ni" else f"abs_{key}.npz")
    if os.path.exists(path):
        print("exists, not rebuilt:", os.path.basename(path), flush=True); continue
    t0 = time.time()
    if kind == "ni":
        calib.build_ni_table(N_POS, N_NEG, MARGIN, M, SEED, path + ".tmp.npz")
    else:
        calib.build_abs_table(N_POS, N_NEG, TAUS, M, SEED, path + ".tmp.npz")
    os.replace(path + ".tmp.npz", path)
    print(time.strftime("%Y-%m-%dT%H:%M:%S"), os.path.basename(path), f"{time.time()-t0:.0f}s", flush=True)
print("TABLES DONE", flush=True)
