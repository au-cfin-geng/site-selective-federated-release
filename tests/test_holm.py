"""Holm step-down of sitecal.policies against the original implementation, with and without a restricted family.
Usage: python3 -I tests/test_holm.py [path to the original implementation]   (default: tests/oracle/final_policy_comparison.py)
"""
import os, sys, importlib.util
import numpy as np
from sitecal import policies
_orig = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "oracle", "final_policy_comparison.py")
s = importlib.util.spec_from_file_location("orig", _orig); orig = importlib.util.module_from_spec(s); s.loader.exec_module(orig)
rng = np.random.default_rng(3)
for K in (1, 2, 3, 5, 10):
    p = rng.random((5000, K)) ** 3
    valid = np.ones_like(p, bool)
    mine = policies.holm(p, 0.05, valid)
    ref = np.array([orig.holm_reject(row, 0.05) for row in p])
    assert (mine == ref).all(), K
# restricted family: invalid columns must never be rejected and must not count in m
p = rng.random((3000, 4)) ** 4; valid = rng.random((3000, 4)) < 0.7
mine = policies.holm(p, 0.05, valid)
for b in range(3000):
    idx = np.where(valid[b])[0]
    ref = np.zeros(4, bool)
    if len(idx): ref[idx] = orig.holm_reject(p[b, idx], 0.05)
    assert (mine[b] == ref).all()
print("Holm tests passed")
