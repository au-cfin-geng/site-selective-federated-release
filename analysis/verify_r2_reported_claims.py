"""Verification of the statements that the second revision (R2) of the article corrected or clarified.

Each check recomputes, from results produced by this repository, the numbers behind one corrected or clarified statement
and compares them, formatted as printed, with the R2 wording (column `printed`). It is an additional check: it reads
results and changes nothing; the analysis scripts are unchanged. Run it after `make analysis`. The check on the PI-CAI
critical margins (C17) runs only if the PI-CAI-derived results are present (docs/PICAI_INPUTS.md); otherwise it is
reported as SKIPPED.
Writes <results>/tables/verified_r2_claims.csv.
Usage: python3 -I analysis/verify_r2_reported_claims.py [--results DIR]   (exit code 1 if any check fails)
"""
import argparse
import csv
import glob
import json
import math
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

from sitecal import calib, core
from sitecal import paths as P

ap = argparse.ArgumentParser()
ap.add_argument("--results", default=P.RESULTS)
RES = os.path.abspath(ap.parse_args().results)
F = lambda *p: os.path.join(RES, *p)
rows = []


def check(cid, finding, where, printed, recomputed, ok, note=""):
    rows.append({"id": cid, "finding": finding, "where": where, "printed": printed, "recomputed": recomputed,
                 "status": "PASS" if ok else "FAIL", "note": note})


def skip(cid, finding, where, printed, note):
    rows.append({"id": cid, "finding": finding, "where": where, "printed": printed, "recomputed": "", "status": "SKIPPED", "note": note})


on_grid = lambda a, r: bool(np.isclose(calib.GRID_A, a).any() and np.isclose(calib.GRID_R, r).any())
main24 = [s for s in (json.load(open(f)) for f in sorted(glob.glob(F("protocol1", "policy_benchmark", "e4_scenarios", "*.json"))))
          if s["family"] in ("original", "new")]
assert len(main24) == 24, f"expected the 24 main policy scenarios in {RES}, found {len(main24)}"
e3 = pd.read_csv(F("protocol1", "validity", "e3_family_cells.csv"))
f3 = pd.read_csv(F("protocol2", "summary", "e7_3b_family.csv"))
f4 = pd.read_csv(F("protocol2", "summary", "e7_4b_family.csv"))
SHAPE = ["uneq_var_b0.6", "crossing_roc"]

# C1 (Methods 2.5): single-site evaluations between the grid values; family-wise and policy evaluations at and between them
e2 = [json.load(open(f)) for f in glob.glob(F("protocol1", "validity", "e2_cells", "*.json"))]
e2 = [c for c in e2 if "infeasible" not in c]
ss_on = sum(1 for c in e2 if c["a0"] is not None and on_grid(c["a0"], c["rho"]))
fam = [(a, r) for a, r in zip(e3.a0, e3.rho)] + [(a, r) for a, r in zip(f3.a0, f3.rho)] + [(a, r) for a, r in zip(f4.a0, f4.rho)]
fam_on = sum(on_grid(a, r) for a, r in set(fam)); fam_off = len(set(fam)) - fam_on
pol = {(a, r) for s in main24 for a, r in zip(s["a0"] if isinstance(s["a0"], list) else [s["a0"]] * len(s["rho"]), s["rho"])}
pol_on = sum(on_grid(a, r) for a, r in pol); pol_off = len(pol) - pol_on
check("C1", "F-08a", "Methods 2.5", "single-site: between grid values; family-wise and policy: at and between them",
      f"single-site cells on the grid: {ss_on} of {len(e2)}; family-wise settings at/between: {fam_on}/{fam_off}; "
      f"policy settings at/between: {pol_on}/{pol_off}", ss_on == 0 and fam_on > 0 and fam_off > 0 and pol_on > 0 and pol_off > 0)

# C2 (Methods 2.5): between-grid stress families with half of the sites strictly inferior; least favourable settings
p3 = f3[f3.policy == "P5_cal_holm"]; p4 = f4[f4.policy == "P5_cal_holm"]
cfg = p3.config.value_counts().to_dict()
check("C2", "F-09", "Methods 2.5", "all sites at the margin; between the grid values also half strictly inferior; least favourable settings",
      f"between-grid stress families: {cfg.get('all_boundary', 0)} all at the margin, {cfg.get('boundary_plus_inferior', 0)} with half "
      f"strictly inferior (of {len(p3)}); least favourable settings: {len(p4)}",
      cfg.get("boundary_plus_inferior", 0) == len(p3) / 2 and len(p4) == 12)

# C3 (Table 2 caption): extended grid, correlation 0.3 between the grid values
ext = e3[(e3.block == "b_fresh_eligible") & (e3.policy == "P5_cal_holm")]
off = sorted({r for r in ext.rho if not np.isclose(calib.GRID_R, r).any()})
check("C3", "F-08b", "Table 2 caption", "in the extended grid, the correlation 0.3 lies between them",
      f"extended-grid correlations off the grid: {off}; settings with 0.3: {int(np.isclose(ext.rho, 0.3).sum())} of {len(ext)}",
      off == [0.3] and np.isclose(ext.rho, 0.3).sum() == len(ext) / 2)

# C4 (Table 2 caption): least favourable settings
lf = p4.groupby(["a0", "rho"]).size().to_dict()
check("C4", "F-08c", "Table 2 caption", "incumbent AUROC 0.62, correlation 0.92; original stress values (0.85, 0.90)",
      "; ".join(f"({a:.2f}, {r:.2f}): {n}" for (a, r), n in sorted(lf.items())),
      set(lf) == {(0.62, 0.92), (0.85, 0.90)} and lf[(0.62, 0.92)] == 8 and lf[(0.85, 0.90)] == 4)

# C5 (Supplement S3): coverage of the Berger-Boos box, upper limit of the two-sided 95% Wilson interval below 0.999
box = [json.load(open(f)) for f in glob.glob(F("protocol2", "e7_1_box", "*.json")) if not f.endswith("diagnostics.json")]
box = [c for c in box if c.get("with_coverage") and "infeasible" not in c]
hi = [float(core.wilson(c["coverage_counts"]["joint"], c["M"])[1]) for c in box]
pt = [c["coverage_counts"]["joint"] / c["M"] for c in box]
check("C5", "F-04", "Supplement S3", "the upper limit of the 95% Wilson confidence interval ... was below the nominal 0.999 in 103 of the 120 cells",
      f"{sum(h < 0.999 for h in hi)} of {len(box)} cells (z = 1.96); point estimate below 0.999 in {sum(p < 0.999 for p in pt)}",
      sum(h < 0.999 for h in hi) == 103 and len(box) == 120)

# C6 (Supplement S4): F+/F-hat at the level 0.05 over the grid nodes of the 13 designs
d = json.load(open(F("protocol2", "e7_1_box", "e7_1_table_diagnostics.json")))["designs"]
r05 = [x["ratio_Fup_over_Fhat"][0] for x in d.values()]
assert all(abs(r["level"] - 0.05) < 1e-12 for r in r05)
lo, hi_ = min(r["min"] for r in r05), max(r["max"] for r in r05)
check("C6", "F-05", "Supplement S4", "1.03--1.05", f"{lo:.2f}--{hi_:.2f} ({lo:.4f}--{hi_:.4f}; {len(d)} designs)", f"{lo:.2f}--{hi_:.2f}" == "1.03--1.05")

# C7 (Supplement S6): variant that keeps abstaining sites in Holm's family
m3 = f3[(f3.policy == "P5m_cal_holm_abstain_in_m") & ~f3.mech.isin(SHAPE)]; m4 = f4[f4.policy == "P5m_cal_holm_abstain_in_m"]
a, b = m3.fwer.max(), m4.fwer.max()
exact = all(abs(v * m - round(v * m)) < 1e-6 for v, m in ((a, m3.loc[m3.fwer.idxmax(), "M"]), (b, m4.loc[m4.fwer.idxmax(), "M"])))
tab = F("supplement_tables", "gen", "t_s14worst.tex")
s9 = ("Table S9 prints " + ("0.054" if os.path.exists(tab) and "0.054" in open(tab).read() else "?")) if os.path.exists(tab) else "Table S9 not generated"
check("C7", "F-02", "Supplement S6", "maximum FWER 0.0522 (between grid values, outside the ROC-shape departures) and 0.0545 (least favourable)",
      f"{a:.4f} ({int(round(a * m3.loc[m3.fwer.idxmax(), 'M']))} of {int(m3.loc[m3.fwer.idxmax(), 'M'])}) and {b:.4f} "
      f"({int(round(b * m4.loc[m4.fwer.idxmax(), 'M']))} of {int(m4.loc[m4.fwer.idxmax(), 'M'])}); {s9}",
      f"{a:.4f}" == "0.0522" and f"{b:.4f}" == "0.0545" and exact)

# C8 (Table S1): non-inferior but inadequate testable sites in the 24 main scenarios
sites = []
for s in main24:
    for k, (dl, ac, el) in enumerate(zip(s["delta"], s["auc_c"], s["eligibility"])):
        if dl > -s["margin"] + 1e-12 and ac < 0.70 - 1e-12 and el == "ELIGIBLE":
            p5 = s["metrics"]["P5_cal_holm"]["site_release_rate"][k]; p6 = s["metrics"]["P6_cal_holm_abs"]["site_release_rate"][k]
            sites.append(((p5 - p6) / p5 if p5 > 0 else 1.0, p6))
ret, rel = min(x for x, _ in sites), max(y for _, y in sites)
check("C8", "F-01", "Table S1", "all eight ...: retained 99.5--100% of the calibrated rule's releases; released in at most 0.41%",
      f"{len(sites)} sites; retained {100 * ret:.1f}--100%; released at most {100 * rel:.2f}%",
      len(sites) == 8 and f"{100 * ret:.1f}" == "99.5" and f"{100 * rel:.2f}" == "0.41")

# C9 (Table S29 caption): Monte Carlo standard error of the ratio at 0.005 (60,000 replicates)
sp = json.load(open(F("site_profiles", "site_evidence_profiles.json")))
fx = json.load(open(F("site_profile_checks", "fig3_checks_and_sensitivity.json")))
ratios = [c["ratio_uncalibrated"]["0.005"] for p_ in sp["cells"] for c in sp["cells"][p_] + fx["C3_extended_cells"][p_]
          if c["n_pos"] in (11, 15, 20, 30, 60, 120, 240)]
se = lambda r: math.sqrt(r * 0.005 * (1 - r * 0.005) / 60000) / 0.005
shown = sorted({float(f"{r:.1f}") for r in ratios})
check("C9", "F-17", "Table S29 caption", "0.06--0.14", f"{se(shown[0]):.2f}--{se(shown[-1]):.2f} (ratios {shown[0]:.1f}--{shown[-1]:.1f} as printed)",
      f"{se(shown[0]):.2f}--{se(shown[-1]):.2f}" == "0.06--0.14")

# C10 (Results 3.3): calibrated Holm under the other mechanisms in the stress settings
o3 = p3[~p3.mech.isin(SHAPE)]
check("C10", "F-10", "Results 3.3", "under the other mechanisms in the stress settings (largest 0.053; no setting's 95% interval above 0.05)",
      f"largest {o3.fwer.max():.3f} ({o3.fwer.max():.5f}); lower bounds above 0.05: {int((o3.fwer_lo > 0.05).sum())}; "
      f"least favourable settings (reported separately): largest {p4.fwer.max():.3f}, lower bounds above 0.05: {int((p4.fwer_lo > 0.05).sum())}",
      f"{o3.fwer.max():.3f}" == "0.053" and int((o3.fwer_lo > 0.05).sum()) == 0)

# C11 (Results 3.3): upper edge of the calibration range
c3 = pd.read_csv(F("protocol2", "summary", "e7_3a_corner.csv")); c3 = c3[~c3.infeasible.astype(bool)]
ht, cm = c3[c3.mech == "bi_t3"].p_cal_r005.max(), c3[c3.mech == "mixture_casemix"].p_cal_r005.max()
check("C11", "F-19", "Results 3.3", "1.8 and 1.9 times nominal under heavy-tailed classes and case mix, respectively",
      f"{ht:.1f} and {cm:.1f} ({ht:.3f}, {cm:.3f})", f"{ht:.1f}" == "1.8" and f"{cm:.1f}" == "1.9")

# C12 (Figure 2 caption): orange markers and the dotted 1.2 line are drawn in panel B only (figure code)
src = open(os.path.join(P.REPO, "analysis", "make_fig2_events.py")).read()
panel_b = "axB.axhline(1.2" in src and "axB.scatter(" in src and "axA.axhline(1.2" not in src and "axA.scatter(" not in src
check("C12", "F-20", "Figure 2 caption", "in B, orange: largest value under unequal-variance or crossing ROC curves, and dotted line: 1.2",
      "orange markers and 1.2 line drawn on panel B only" if panel_b else "drawn elsewhere", panel_b, "checked in analysis/make_fig2_events.py")

# C13 / C14 (Results 3.4; Supplement S7): the replicated scenarios are those whose true nulls all lie at the margin
allm = sorted(s["name"] for s in main24
              if any(abs(dl + s["margin"]) < 1e-12 and el == "ELIGIBLE" for dl, el in zip(s["delta"], s["eligibility"]))
              and not any(dl < -s["margin"] - 1e-12 for dl in s["delta"]))
bases = sorted({json.load(open(f))["base"] for f in glob.glob(F("protocol2", "e7_5_scenarios", "*.json"))})
m5 = pd.read_csv(F("protocol2", "summary", "e7_5_scenarios.csv")); c5 = m5[m5.policy == "P5_cal_holm"]
for cid, fnd, where in (("C13", "F-03b", "Results 3.4"), ("C14", "F-03a", "Supplement S7")):
    check(cid, fnd, where, "the three scenarios (federations) whose true nulls all lie at the margin; 3 of 15 variants above 0.05 (up to 0.061)",
          f"scenarios with all true nulls at the margin: {allm}; replicated: {bases}; calibrated Holm above 0.05 in "
          f"{int((c5.FWER > 0.05).sum())} of {len(c5)} (up to {c5.FWER.max():.3f})",
          allm == bases and len(bases) == 3 and int((c5.FWER > 0.05).sum()) == 3 and len(c5) == 15 and f"{c5.FWER.max():.3f}" == "0.061")


# C15 / C16 (captions of Tables S3 and S4): FWER10 = 1 - (1 - s)^10, s = proportion of all null replicates in which the
# site was tested and rejected at Holm's first level; relationship to Proposition 1 with a random number of tested sites
def fwer10(c, kind):
    M = c["M"]
    if kind == "original":                                   # uncalibrated test at 0.025/10
        assert abs(c["levels_raw"][19] - 0.0025) < 1e-12
        return 1 - (1 - c["counts"]["p_raw"][19] / M) ** 10
    if kind == "nominal":                                    # uncalibrated test at 0.05/10
        assert abs(c["levels"][9] - 0.005) < 1e-12
        return 1 - (1 - c["counts"]["p_raw"][9] / M) ** 10
    return 1 - (1 - c["counts_inside"]["p_cal"][9] / M) ** 10   # calibrated, tested and rejected at 0.005


def prop1(c):
    """Proposition 1 for ten independent sites at the margin, each tested with probability q (number tested random)."""
    M, q = c["M"], c["inside_rate"]
    return sum(stats.binom.pmf(m0, 10, q) * (1 - (1 - c["counts_inside"]["p_cal"][m0 - 1] / M / q) ** m0) for m0 in range(1, 11)) if q > 0 else 0.0


S3 = {"binormal_gauss": (0.167, 0.048), "uneq_var_b0.6": (0.280, 0.077), "uneq_var_b1.5": (0.132, 0.040), "crossing_roc": (0.308, 0.114),
      "class_rho_pos_low": (0.084, 0.057), "class_rho_neg_low": (0.074, 0.045), "t3_copula": (0.155, 0.044), "clayton": (0.091, 0.044),
      "clayton_survival": (0.145, 0.047), "ties_round20": (0.173, 0.047), "floor_mass0.4": (0.153, 0.038), "mixture_casemix": (0.154, 0.055),
      "bi_t3": (0.223, 0.050), "plasmode_heart": (0.088, 0.041)}       # printed in Table S3 (original, calibrated)
bym = {}
for c in e2:
    if c["mech"] != "monotone_logistic":
        bym.setdefault(c["mech"], []).append(c)
got = {m: (max(fwer10(c, "original") for c in cs), max(fwer10(c, "calibrated") for c in cs)) for m, cs in bym.items()}
dp = max(max(prop1(c) for c in cs) - got[m][1] for m, cs in bym.items())
same = all(f"{got[m][0]:.3f}" == f"{v[0]:.3f}" and f"{got[m][1]:.3f}" == f"{v[1]:.3f}" for m, v in S3.items())
check("C15", "F-18", "Table S3 caption", "largest value over the cells of 1-(1-s)^10 (0.025/10 original, 0.05/10 calibrated); "
      "with abstention Proposition 1 gives values up to 0.002 higher",
      f"{sum(f'{got[m][0]:.3f}' == f'{v[0]:.3f}' and f'{got[m][1]:.3f}' == f'{v[1]:.3f}' for m, v in S3.items())} of {len(S3)} rows "
      f"reproduce the printed pairs; largest Proposition-1 excess {dp:.4f}", same and round(dp, 3) == 0.002)

S4 = {("binormal_gauss", 1.0, 1.0): (0.048, 0.229), ("uneq_var_b0.6", 0.6, 0.6): (0.077, 0.347), ("uneq_var_b1.5", 1.5, 1.5): (0.040, 0.182),
      ("crossing_roc", 0.7, 1.3): (0.114, 0.369), (0.9, 0.9): (0.052, 0.240), (0.8, 0.8): (0.054, 0.273), (0.7, 0.7): (0.066, 0.312),
      (0.85, 1.15): (0.070, 0.307), (1.15, 0.85): (0.042, 0.145), (1.3, 0.7): (0.042, 0.089)}   # printed in Table S4 (calibrated, nominal)
groups = {k: bym[k[0]] for k in S4 if isinstance(k[0], str)}
for f in glob.glob(F("slope_series", "slope_cells", "*.json")):
    c = json.load(open(f)); groups.setdefault((c["b_c"], c["b_0"]), []).append(c)
ok4, dp4 = 0, 0.0
for k, v in S4.items():
    cs = groups.get(k, [])
    if cs:
        cal, nom = max(fwer10(c, "calibrated") for c in cs), max(fwer10(c, "nominal") for c in cs)
        ok4 += f"{cal:.3f}" == f"{v[0]:.3f}" and f"{nom:.3f}" == f"{v[1]:.3f}"
        dp4 = max(dp4, max(prop1(c) for c in cs) - cal)
check("C16", "F-18", "Table S4 caption", "defined as in Table S3, both at Holm's first level 0.05/10",
      f"{ok4} of {len(S4)} rows reproduce the printed pairs; largest Proposition-1 excess {dp4:.4f}", ok4 == len(S4) and round(dp4, 3) <= 0.002)

# C17 (Supplement S9): RUMC critical margins with the Monte Carlo estimate (PI-CAI-derived results)
k6p = F("critical_margins", "k6_critical_margins.json")
if os.path.exists(k6p):
    k6 = json.load(open(k6p))
    o = {r["delta"]: r["P5_cal_holm_Fhat"][0] for r in k6["original_140"]["path"]}
    c_ = {r["delta"]: r["P5_cal_holm_Fhat"][0] for r in k6["complete_203"]["path"]}
    between = [x for x in o if 0.035 < x < 0.040]
    co = k6["complete_203"]["critical_margin"]["P5_cal_holm_Fhat"]["RUMC"]
    check("C17", "F-07", "Supplement S9", "released at 0.040 but not at 0.035 (margins in between not evaluated); 0.021 or more in the complete reserve",
          f"original cohort: released at 0.040 {o.get(0.04)}, at 0.035 {o.get(0.035)}, margins evaluated in between {between}; complete "
          f"reserve: critical {co['critical']} (interval {co['interval']}, monotone {co['monotone']})",
          o.get(0.04) is True and o.get(0.035) is False and not between and co["critical"] == 0.021 and co["monotone"] and c_.get(0.02) is False)
else:
    skip("C17", "F-07", "Supplement S9", "released at 0.040 but not at 0.035; 0.021 or more in the complete reserve",
         "needs the PI-CAI critical margins (critical_margins/k6_critical_margins.json), which need restricted inputs")

# T17 (Supplement S7, retained unchanged): share of site-replicates outside the calibration range under calibrated Holm
rr = pd.read_csv(F("protocol1", "policy_benchmark", "e4_retention_reasons.csv")); r5 = rr[rr.policy == "P5_cal_holm"]
names = [s["name"] for s in main24]
a_all, a_main, mx = 100 * r5.R_V.mean(), 100 * r5[r5.scenario.isin(names)].R_V.mean(), 100 * r5.R_V.max()
check("T17", "F-21", "Supplement S7 (unchanged)", "0.16% of site-replicates on average; at most 4.1% at any site",
      f"{a_all:.3f}% over all records, {a_main:.3f}% over the 24 main scenarios; at most {mx:.2f}%",
      f"{a_all:.2f}" == "0.16" and f"{a_main:.2f}" == "0.16" and f"{mx:.1f}" == "4.1")

out = F("tables", "verified_r2_claims.csv")
os.makedirs(os.path.dirname(out), exist_ok=True)
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
n = {k: sum(r["status"] == k for r in rows) for k in ("PASS", "FAIL", "SKIPPED")}
print(f"{len(rows)} R2 statements checked: {n['PASS']} pass, {n['FAIL']} fail, {n['SKIPPED']} skipped (written to {out})")
for r in rows:
    print(f"  {r['status']:<7} {r['id']:<4} {r['where']:<26} {r['recomputed']}")
sys.exit(1 if n["FAIL"] else 0)
