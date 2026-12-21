"""Smoke test (about half a minute): the library end to end on a reduced Monte Carlo size.

Builds a small calibration table for one site design, simulates one federation of three sites, computes uncalibrated
and calibrated p-values, applies Holm's procedure and checks basic properties. Everything is written to a temporary
folder and deleted. This checks that the installation works; it is not evidence (the reported results use the
experiment scripts with the published Monte Carlo sizes).

Usage: python3 -I scripts/smoke_test.py
"""
import os
import tempfile
import time

import numpy as np

from sitecal import calib, core, dgp, federation, policies


def main():
    t0 = time.time()
    with tempfile.TemporaryDirectory() as d:
        # 1. calibration table for 17 patients with and 76 without the outcome, margin 0.05, 2,000 replicates per grid point
        calib.build_ni_table(17, 76, 0.05, M=2000, seed=1, out_path=os.path.join(d, "ni_17x76_d050.npz"))
        store = calib.TableStore(d)
        tab = store.ni(17, 76, 0.05)
        assert tab.counts.shape == (len(calib.GRID_A), len(calib.GRID_R), len(calib.U_GRID))
        assert np.all(np.diff(tab.counts, axis=-1) >= 0), "tabulated null CDF must be non-decreasing in u"
        print(f"calibration table built: {tab.counts.shape[0] * tab.counts.shape[1]} grid points, {tab.M} replicates each")

        # 2. one federation of three sites with the candidate at the margin (null) at the first site
        sites = [federation.site_spec(17, 76, "binormal_gauss", 0.80, d_, 0.9) for d_ in (-0.05, 0.03, 0.05)]
        pol, stats_list, elig = federation.simulate(np.random.default_rng(2), sites, 2000, 0.05, store, taus=())
        p_raw = np.column_stack([s["p_raw"] for s in stats_list])
        p_cal = np.column_stack([s["p_cal"] for s in stats_list])
        assert np.all((p_cal >= 0) & (p_cal <= 1)) and np.all((p_raw >= 0) & (p_raw <= 1))
        rel = pol["P5_cal_holm"]
        assert rel.shape == (2000, 3)
        print("release rate of calibrated Holm per site (null, +0.03, +0.05):", np.round(rel.mean(axis=0), 3))
        print("uncalibrated vs calibrated p-value, median at the null site:", np.round(np.median(p_raw[:, 0]), 4), np.round(np.median(p_cal[:, 0]), 4))

        # 3. Holm on a fixed example, and paired DeLong on a tiny data set against a direct pairwise computation
        p = np.array([[0.004, 0.03, 0.2]])
        assert policies.holm(p, 0.05, np.ones_like(p, bool)).tolist() == [[True, False, False]]
        rng = np.random.default_rng(3)
        pc, nc, p0, n0 = (rng.normal(size=(1, n)) for n in (6, 9, 6, 9))
        r = core.delong_paired(pc, nc, p0, n0)
        psi = lambda a, b: (a[:, None] > b[None, :]) + 0.5 * (a[:, None] == b[None, :])
        assert abs(r["auc_c"][0] - psi(pc[0], nc[0]).mean()) < 1e-12 and abs(r["auc_0"][0] - psi(p0[0], n0[0]).mean()) < 1e-12
    print(f"SMOKE TEST PASSED in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
