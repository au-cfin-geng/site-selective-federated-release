"""Evaluate the pre-declared criteria C1-C4 and hypotheses H1-H6 (protocol PU01-R1 v1.0, section 9) from the result files.

Writes protocol_criteria_outcomes.json and a LaTeX table for Supplementary Section S1.
Usage: python3 -I check_protocol_criteria.py <revision root>
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

from sitecal import paths as P  # noqa: E402
from sitecal import core  # noqa: E402

INDEPENDENT = ["uneq_var_b0.6", "uneq_var_b1.5", "crossing_roc", "class_rho_pos_low", "class_rho_neg_low", "t3_copula", "clayton",
               "clayton_survival", "ties_round20", "floor_mass0.4", "mixture_casemix", "bi_t3", "plasmode_heart"]
out = {}

# ---------- E2: component criterion of C2, at every Holm level 0.05/j, j = 1..10 ----------
e2 = {}
for f in glob.glob(P.legacy("06_ROBUSTNESS_VALIDATION", "e2_cells", "*.json")):
    c = json.load(open(f))
    if "infeasible" in c:
        continue
    M = c["M"]
    fails = []
    for j, lev in enumerate(c["levels"]):
        k = c["counts"]["p_cal"][j]
        lo, _ = core.wilson(k, M)
        if k / M > 1.2 * lev and lo > lev:
            fails.append(j + 1)
    e2.setdefault(c["mech"], []).append({"cell": c["id"], "fail_levels_j": fails,
                                         "max_ratio": max(c["counts"]["p_cal"][j] / M / lev for j, lev in enumerate(c["levels"]))})

# ---------- E3 ----------
e3 = pd.read_csv(P.legacy("06_ROBUSTNESS_VALIDATION", "e3_family_cells.csv"))
a, b, cst = (e3[e3.block == x] for x in ("a_original_grid", "b_fresh_eligible", "c_mechanism_stress"))

def pol(d, p):
    return d[d.policy == p]

c1 = {blk: {"cells": int(len(pol(d, "P5_cal_holm"))), "cells_lower_bound_gt_005": int((pol(d, "P5_cal_holm").fwer_lo > 0.05).sum()),
            "max_fwer": float(pol(d, "P5_cal_holm").fwer.max())} for blk, d in (("E3a", a), ("E3b", b))}
out["C1"] = {"definition": "P5 has no cell with Wilson lower bound > 0.05 in E3(a) and E3(b)", **c1,
             "met": all(v["cells_lower_bound_gt_005"] == 0 for v in c1.values())}

c2 = {}
for mech in ["binormal_gauss"] + INDEPENDENT:
    cells = e2.get(mech, [])
    n_fail_e2 = sum(1 for r in cells if r["fail_levels_j"])
    s = pol(cst, "P5_cal_holm")
    s = s[s.mech == mech]
    n_fail_e3 = int((s.fwer_lo > 0.05).sum()) if len(s) else None
    c2[mech] = {"e2_cells": len(cells), "e2_cells_failing_any_level": n_fail_e2,
                "e2_fail_levels": sorted({j for r in cells for j in r["fail_levels_j"]}),
                "e2_max_ratio_any_level": round(max(r["max_ratio"] for r in cells), 3) if cells else None,
                "e3c_cells": int(len(s)), "e3c_cells_lower_bound_gt_005": n_fail_e3,
                "e3c_max_fwer": round(float(s.fwer.max()), 4) if len(s) else None,
                "robust": n_fail_e2 == 0 and (n_fail_e3 in (0, None))}
out["C2"] = {"definition": "robust under X iff no E3(c) cell for X has Wilson lower bound > 0.05 and no E2 cell has calibrated "
                           "size > 1.2 x nominal at some 0.05/j with 95% lower bound above nominal",
             "per_mechanism": c2,
             "independent_settings_robust": [m for m in INDEPENDENT if c2[m]["robust"]],
             "independent_settings_not_robust": [m for m in INDEPENDENT if not c2[m]["robust"]]}

pw = json.load(open(P.legacy("06_ROBUSTNESS_VALIDATION", "e3_power_P5_vs_P4.json")))
pa = pol(a, "P5_cal_holm").dropna(subset=["power"]).set_index(["mech", "design", "K", "config", "a0", "rho"]).power
pb = pol(a, "P4_holm_025").dropna(subset=["power"]).set_index(["mech", "design", "K", "config", "a0", "rho"]).power
diff = (pa - pb).dropna()
out["C3"] = {"definition": "mean per-site power P5 vs P4 over E3(a) power cells, paired difference with MC SE",
             "cells": int(len(diff)), "mean_P5": float(pa.mean()), "mean_P4": float(pb.mean()), "mean_diff": float(diff.mean()),
             "se_of_mean_diff_between_cells": float(diff.std(ddof=1) / np.sqrt(len(diff))), "min_diff": float(diff.min()),
             "max_diff": float(diff.max()), "check_against_json_mean_diff": pw["mean_diff"]}
out["C4"] = {"definition": "per-scenario metrics with paired MC SEs; frontier", "reported_in": "Supplement S7 (Tables S5-S8)"}

# ---------- Hypotheses ----------
out["H1"] = {"statement": "C1 holds", "supported": out["C1"]["met"]}
p4b = pol(b, "P4_holm_025")
out["H2"] = {"statement": "P4 has >= 1 E3(b) cell with point FWER > 0.05", "cells_point_gt_005": int((p4b.fwer > 0.05).sum()),
             "max": float(p4b.fwer.max()), "supported": bool((p4b.fwer > 0.05).any())}
out["H3"] = {"statement": "P5 mean power >= P4 on E3(a)", "mean_P5": out["C3"]["mean_P5"], "mean_P4": out["C3"]["mean_P4"],
             "supported": out["C3"]["mean_P5"] >= out["C3"]["mean_P4"]}
w5, w4 = pol(cst, "P5_cal_holm").fwer.max(), pol(cst, "P4_holm_025").fwer.max()
out["H4"] = {"statement": "P5 worst FWER in E3(c) <= P4 worst FWER in E3(c)", "P5_worst": float(w5), "P4_worst": float(w4),
             "supported": bool(w5 <= w4)}

e4 = pd.read_csv(P.legacy("05_POLICY_BENCHMARK", "e4_metrics_long.csv"))
core24 = e4[e4.family.isin(["original", "new"])]
with_null = core24[core24.n_unacceptable > 0].scenario.unique()
p1 = core24[(core24.policy == "P1_local") & core24.scenario.isin(with_null)].set_index("scenario").FWER
pg = core24[(core24.policy == "PG_pooled")].set_index("scenario").FWER
ben = core24[core24.n_beneficial > 0]
allsites = ["P0a_allsites_matched", "P0b_allsites_own", "P0c_allsites_cal"]
h5c = {}
for sc, g in ben.groupby("scenario"):
    g = g.set_index("policy").E_beneficial_releases
    others = g.drop(allsites)
    h5c[sc] = {"max_allsites": float(g[allsites].max()), "min_other": float(others.min()), "argmin_other": str(others.idxmin()),
               "holds": bool(g[allsites].max() <= others.min())}
out["H5"] = {"statement": "P1 FWER > 0.05 in boundary-heavy scenarios; PG releases at a harmed site in D1/D5; P0a/P0b/P0c have the "
                          "fewest beneficial releases whenever K >= 3 or any site is ineligible",
             "note": "'boundary-heavy' was not operationalised in the protocol; all 24 main scenarios with at least one true-null site are reported",
             "P1_fwer_in_scenarios_with_null_sites": {k: round(float(v), 4) for k, v in p1.items()},
             "P1_scenarios_gt_005": int((p1 > 0.05).sum()), "P1_scenarios_with_null_sites": int(len(p1)),
             "PG_fwer_D1": float(pg["D1_benefit_harm_mix"]), "PG_fwer_D5": float(pg["D5_large_heterogeneous_K15"]),
             "allsites_fewest_beneficial": h5c,
             "allsites_fewest_holds_in": int(sum(v["holds"] for v in h5c.values())), "scenarios_with_beneficial_sites": len(h5c)}

rr = pd.read_csv(P.legacy("05_POLICY_BENCHMARK", "e4_retention_reasons.csv"))
# sites with a non-inferior (true Delta > -delta) but absolutely inadequate candidate (AUROC < tau = 0.70)
low = [("D3_poor_absolute_performance", 0), ("D3_poor_absolute_performance", 2),
       ("D8_picai_like_2", 1), ("D8_picai_like_3", 1), ("D8_picai_like_4", 1)]
h6 = {}
for sc, site in low:
    r6 = rr[(rr.scenario == sc) & (rr.site == site) & (rr.policy == "P6_cal_holm_abs")]
    r5 = rr[(rr.scenario == sc) & (rr.site == site) & (rr.policy == "P5_cal_holm")]
    h6[f"{sc}|site{site}"] = {"P6_R_C": float(r6.R_C.iloc[0]), "P6_release": float(r6.RELEASE.iloc[0]),
                              "P5_release": float(r5.RELEASE.iloc[0]),
                              "share_of_P5_releases_retained_by_P6": float(r6.R_C.iloc[0] / r5.RELEASE.iloc[0]) if r5.RELEASE.iloc[0] > 0 else None}
out["H6"] = {"statement": "P6 retains PCNN-like low-AUROC sites (R_C) more often than P5 releases them",
             "note": ("ill-posed as written: R_C under P6 is defined as 'released by P5 but not by P6', so its frequency cannot exceed "
                      "P5's release frequency. Reported: R_C and release frequencies at every non-inferior but inadequate site "
                      "(D3 sites 1 and 3; the PCNN-like site in D8 variants 2-4)"),
             "sites": h6, "supported_as_written": all(v["P6_R_C"] > v["P5_release"] for v in h6.values()),
             "max_P6_release_at_these_sites": max(v["P6_release"] for v in h6.values())}

json.dump(out, open(P.legacy("09_REPRODUCIBILITY", "protocol_criteria_outcomes.json"), "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
