"""Summarise the exploratory ROC-slope series (Protocol 7) together with the archived slope settings.

Criterion V is computed exactly as in 09_REPRODUCIBILITY/check_protocol_criteria.py (calibrated p-value over all replicates;
ratio > 1.2 and Wilson 95% lower bound above the level at some Holm level 0.05/j). The implied ten-site FWER uses the
rate of sites that are tested and rejected (as in 06_ROBUSTNESS_VALIDATION/analyze_e2_e3.py). Both versions of the ratio
(all replicates; tested and rejected) are reported.
Usage: python3 -I analyze_slope_series.py
"""
import glob, json, os, sys
import numpy as np
from sitecal import paths as P  # noqa: E402
from sitecal import core  # noqa: E402

ARCH = {"binormal_gauss": ("Binormal model (archived)", 1.0, 1.0), "uneq_var_b0.6": ("Common slope 0.6 (archived)", 0.6, 0.6),
        "uneq_var_b1.5": ("Common slope 1.5 (archived)", 1.5, 1.5), "crossing_roc": ("Crossing, candidate lower (archived)", 0.7, 1.3)}


def cell_stats(c):
    M = c["M"]; lev = c["levels"]
    cal = np.array(c["counts"]["p_cal"]) / M; cal_in = np.array(c["counts_inside"]["p_cal"]) / M
    raw = np.array(c["counts"]["p_raw"][:10]) / M
    fails = []
    for j, l in enumerate(lev):
        k = c["counts"]["p_cal"][j]
        lo, _ = core.wilson(k, M)
        if k / M > 1.2 * l and lo > l:
            fails.append(j + 1)
    return {"design": f"{c['n_pos']}/{c['n_neg']}", "a0": c["a0"], "rho": c["rho"], "fails": fails,
            "cal_max": float(max(cal / np.array(lev))), "cal_005": float(cal[9] / lev[9]), "cal_in_005": float(cal_in[9] / lev[9]),
            "cal_in_max": float(max(cal_in / np.array(lev))), "raw_005": float(raw[9] / lev[9]),
            "fwer10_cal": float(1 - (1 - cal_in[9]) ** 10), "fwer10_raw": float(1 - (1 - raw[9]) ** 10),
            "outside": 1 - c["inside_rate"]}


def summarise(label, b_c, b_0, cells, source):
    s = [cell_stats(c) for c in cells]
    worst = max(s, key=lambda r: r["cal_max"])
    return {"label": label, "b_c": b_c, "b_0": b_0, "source": source, "cells": len(s),
            "cells_failing_V": sum(1 for r in s if r["fails"]),
            "failing_cells": [f"{r['design']}, {r['a0']}, {r['rho']}" for r in s if r["fails"]],
            "cal_max_any_level": max(r["cal_max"] for r in s), "cal_max_005": max(r["cal_005"] for r in s),
            "cal_median_005": float(np.median([r["cal_005"] for r in s])),
            "cal_tested_max_any_level": max(r["cal_in_max"] for r in s), "cal_tested_max_005": max(r["cal_in_005"] for r in s),
            "raw_max_005": max(r["raw_005"] for r in s), "raw_median_005": float(np.median([r["raw_005"] for r in s])),
            "fwer10_cal_max": max(r["fwer10_cal"] for r in s), "fwer10_raw_max": max(r["fwer10_raw"] for r in s),
            "outside_mean": float(np.mean([r["outside"] for r in s])), "outside_max": max(r["outside"] for r in s),
            "worst_cell": f"{worst['design']}, {worst['a0']}, {worst['rho']}", "per_cell": s}


out = []
for mech, (label, b_c, b_0) in ARCH.items():
    cells = [json.load(open(f)) for f in sorted(glob.glob(P.legacy("06_ROBUSTNESS_VALIDATION", "e2_cells", f"{mech}__*.json")))]
    out.append(summarise(label, b_c, b_0, cells, "Protocol 1 (archived)"))
new = {}
for f in sorted(glob.glob(P.legacy("19_FINAL_INDEPENDENT_REVIEW", "results", "slope_cells", "*.json"))):
    c = json.load(open(f)); new.setdefault((c["mech"], c["b_c"], c["b_0"]), []).append(c)
for (label, b_c, b_0), cells in new.items():
    out.append(summarise(label, b_c, b_0, cells, "Protocol 7 (new)"))
out.sort(key=lambda r: (r["b_c"] != r["b_0"], -r["b_c"] if r["b_c"] == r["b_0"] else r["b_c"]))
json.dump({"criterion_V": "ratio > 1.2 and Wilson 95% lower bound above the level at some Holm level 0.05/j, j=1..10 (archived definition)",
           "replicates_per_cell": 60000, "seed_root_new": 20261122, "mechanisms": out},
          open(P.legacy("19_FINAL_INDEPENDENT_REVIEW", "results", "slope_series.json"), "w"), indent=1)
print(f"{'mechanism':42s} b_c  b_0  cells failV  cal max(any) max(.005) med(.005) | tested max(any) | raw max(.005) | FWER10 cal/raw | outside")
for r in out:
    print(f"{r['label']:42s} {r['b_c']:.2f} {r['b_0']:.2f} {r['cells']:4d} {r['cells_failing_V']:5d}   {r['cal_max_any_level']:.2f}        "
          f"{r['cal_max_005']:.2f}      {r['cal_median_005']:.2f}     |   {r['cal_tested_max_any_level']:.2f}         |  {r['raw_max_005']:.2f}        | "
          f"{r['fwer10_cal_max']:.3f}/{r['fwer10_raw_max']:.3f} | {r['outside_mean']:.3f}")
