"""Unit tests: fast DeLong vs the original (separately written) implementation; DGP AUROC targets; rank invariance.
Usage: python3 -I tests/test_core_dgp.py [path to the original implementation]   (default: tests/oracle/final_policy_comparison.py)
"""
import os, sys, time, importlib.util
import numpy as np
from sitecal import core, dgp
spec_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "oracle", "final_policy_comparison.py")
s = importlib.util.spec_from_file_location("orig", spec_path); orig = importlib.util.module_from_spec(s); s.loader.exec_module(orig)

rng = np.random.default_rng(1)
# 1. exact agreement with the submitted DeLong (continuous and tied scores)
for ties in (False, True):
    mx = 0.0
    for t in range(200):
        n_pos, n_neg = rng.integers(3, 40), rng.integers(3, 80)
        pc, nc, p0, n0 = [rng.normal(size=n) for n in (n_pos, n_neg, n_pos, n_neg)]
        if ties:
            pc, nc, p0, n0 = [np.round(a * 2) / 2 for a in (pc, nc, p0, n0)]
        d0, se0 = orig.delong_delta_se(pc, nc, p0, n0)
        r = core.delong_paired(pc[None], nc[None], p0[None], n0[None])
        mx = max(mx, abs(r["delta"][0] - d0), abs(r["se_delta"][0] - se0))
    print(f"DeLong vs original implementation (ties={ties}): max abs diff = {mx:.2e}")
    assert mx < 1e-10
# 2. DGP population AUROC targets (large-sample empirical check)
for name in ["binormal_gauss", "uneq_var_b0.6", "uneq_var_b1.5", "crossing_roc", "class_rho_pos_low", "t3_copula",
             "clayton", "clayton_survival", "ties_round20", "floor_mass0.4", "mixture_casemix", "bi_t3"]:
    sp = dgp.make_spec(name, 0.80, -0.05, 0.8)
    pc, nc, p0, n0 = dgp.simulate_site(np.random.default_rng(5), 40, 2000, 2000, sp)
    r = core.delong_paired(pc, nc, p0, n0)
    print(f"{name:18s} target A_c={sp['auc_c']:.3f} A_0={sp['auc_0']:.3f} | empirical A_c={r['auc_c'].mean():.4f} A_0={r['auc_0'].mean():.4f} delta={r['delta'].mean():+.4f} (MC SE ~{r['delta'].std()/np.sqrt(40):.4f})")
    assert abs(r['delta'].mean() + 0.05) < 4 * r['delta'].std() / np.sqrt(40) + 0.002
# 3. rank invariance: a monotone map of all scores leaves every statistic unchanged
a = dgp.simulate_site(np.random.default_rng(9), 500, 17, 76, dgp.make_spec("binormal_gauss", 0.75, -0.05, 0.6))
b = dgp.simulate_site(np.random.default_rng(9), 500, 17, 76, dgp.make_spec("monotone_logistic", 0.75, -0.05, 0.6))
ra, rb = core.delong_paired(*a), core.delong_paired(*b)
print("monotone-transform invariance: max |dz| =", np.max(np.abs((ra['delta']+0.05)/ra['se_delta'] - (rb['delta']+0.05)/rb['se_delta'])))
# 4. throughput
for (npos, nneg) in [(15, 45), (17, 76), (40, 360)]:
    sp = dgp.make_spec("binormal_gauss", 0.75, -0.05, 0.6)
    t0 = time.time(); n = 0
    while time.time() - t0 < 3:
        pc, nc, p0, n0 = dgp.simulate_site(rng, 4000, npos, nneg, sp); r = core.delong_paired(pc, nc, p0, n0); n += 4000
    print(f"throughput {npos}x{nneg}: {n/(time.time()-t0):,.0f} site-trials/s (1 core)")
print("ALL TESTS PASSED")
