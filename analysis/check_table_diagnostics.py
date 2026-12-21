"""Recompute the statements of Supplementary Section S4 on the non-monotone calibration tables from the table
diagnostics (results/protocol2/e7_1_box/e7_1_table_diagnostics.json): the number of interior grid nodes at which the
tabulated null probability at u = 0.005 has a local maximum in rho, and the designs in which the drop beyond such a
maximum exceeds three Monte Carlo standard errors, sqrt(F1(1 - F1)/M + F2(1 - F2)/M).

Added for the public release: these statements were computed from the diagnostics file but not by a script.
Usage: python3 -I analysis/check_table_diagnostics.py
"""
import json
import math

from sitecal import paths as P

d = json.load(open(P.legacy("12_E7_POST_REVIEW", "e7_1_box", "e7_1_table_diagnostics.json")))
U = 0.005
total, large = 0, {}
for design, x in d["designs"].items():
    nm = x["nonmonotone_rho_nodes_u0.005"]
    total += nm["count"]
    u = [r["u_used"] for r in x["ratio_Fup_over_Fhat"] if abs(r["level"] - U) < 1e-12][0]
    for node in nm["nodes"]:
        f1, f2 = node["inflation"] * u, node["inflation_next_rho"] * u
        se = math.sqrt(f1 * (1 - f1) / x["M"] + f2 * (1 - f2) / x["M"])
        if f1 - f2 > 3 * se:
            large.setdefault(design, []).append((node["A0"], node["rho"], round(node["inflation"], 2), round(node["inflation_next_rho"], 2)))
print(f"designs: {len(d['designs'])}; interior nodes with a local maximum in rho at u = 0.005: {total}")
print(f"designs with a drop of more than three Monte Carlo standard errors: {len(large)}")
for k, v in sorted(large.items()):
    print(f"  {k}: (A0, rho, ratio at the maximum, ratio at the next rho) {v}")
