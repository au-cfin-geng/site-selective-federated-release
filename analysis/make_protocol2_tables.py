"""Supplement S14 tables and the E7 key numbers, built from the E7 outputs (run analyze_e7.py first).

Usage: python3 -I make_s14_tables.py   (E7_OUT overrides the data folder, for development only)
"""
import json, os
import numpy as np
import pandas as pd

from sitecal import paths as P  # noqa: E402
HERE = os.environ.get("E7_OUT", P.legacy("12_E7_POST_REVIEW"))
SUM = os.path.join(HERE, "summary")
TEX = P.legacy("02_SUPPLEMENTARY_MATERIAL", "sections", "s14_tables_generated.tex") if "E7_OUT" not in os.environ \
    else os.path.join(HERE, "s14_tables_generated.tex")
MECH = {"binormal_gauss": "Calibration family $\\mathcal G$", "uneq_var_b0.6": "Unequal variance, $b=0.6$", "uneq_var_b1.5": "Unequal variance, $b=1.5$",
        "crossing_roc": "Crossing ROC curves", "class_rho_pos_low": "Lower dependence in positives", "class_rho_neg_low": "Lower dependence in negatives",
        "t3_copula": "Student-$t_3$ copula", "clayton": "Clayton (lower tail)", "clayton_survival": "Clayton (upper tail)",
        "ties_round20": "Ties: rounding", "floor_mass0.4": "Ties: floor mass", "mixture_casemix": "Case-mix mixture", "bi_t3": "Heavy-tailed classes"}
ABSMECH = {**MECH, "crossing_roc": "Binormal slope 0.7"}
KEY = {}
out = []


def f(x, nd=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "--"
    return f"{x:.{nd}f}"


def table(caption, label, colspec, header, rows, size="scriptsize", sep="2.6pt"):
    out.append(rf"\begin{{table}}[htbp]\centering\{size}\setlength{{\tabcolsep}}{{{sep}}}" + "\n" + rf"\caption{{{caption}}}\label{{{label}}}")
    out.append(rf"\begin{{tabular}}{{@{{}}{colspec}@{{}}}}\toprule" + "\n" + header + r"\\\midrule")
    out.extend(r + r"\\" for r in rows)
    out.append(r"\bottomrule\end{tabular}\end{table}")


def csv(name):
    p = os.path.join(SUM, name + ".csv")
    try:
        d = pd.read_csv(p) if os.path.exists(p) else None
    except pd.errors.EmptyDataError:                      # experiment not run yet
        return None
    return d if d is not None and len(d) else None


def vb(d, cols):
    """Coerce criterion columns to bool (CSV columns with missing values are read as objects)."""
    d = d.copy()
    for c in cols:
        if c in d:
            d[c] = d[c].map(lambda v: str(v).strip().lower() == "true")
    return d


VCOLS = ["p_cal_V", "p_bb_V", "p_cal_cond_V", "p_bb_cond_V", "p_abs_cal_V", "p_abs_raw_V", "p_abs_cal_V025", "infeasible"]


def js(*parts):
    p = os.path.join(HERE, *parts)
    return json.load(open(p)) if os.path.exists(p) else None


# ----------------------------------------------------------------------------- E7.1 box coverage
b = csv("e7_1_box")
if b is not None:
    b = vb(b, VCOLS); b = b[~b.infeasible]
    rows = []
    for (a0, rho), g in b.groupby(["a0", "rho"]):
        rows.append(f"{a0:.2f} & {rho:.2f} & {f(g.cov_joint.min(), 4)} & {int((g.cov_joint_hi < 0.999).sum())} & {f(g.p_cal_rmax.max(), 2)} & "
                    f"{int((~g.p_cal_V).sum())}/{int((~g.p_cal_cond_V).sum())} & {f(g.p_bb_rmax.max(), 2)} & {int((~g.p_bb_V).sum())}/{int((~g.p_bb_cond_V).sum())} & {f(g.abstention.max(), 3)}")
    table("Strict variant's confidence box under $\\mathcal G$ at the margin (E7.1; 100{,}000 replicates per cell; six designs per row). Coverage: smallest joint coverage of the box over the designs (nominal 0.999) and the number of designs whose Wilson upper bound is below 0.999. Size ratios: largest actual-to-nominal ratio over the levels $0.05/j$ and the designs, with the number of designs failing criterion V over all replicates / among replicates in which calibration is available (the site is tested). Abstention: largest rate of nuisance estimates outside the calibrated range.",
          "tab:s14box", "rrcccccccc", r"$A_0$ & $\rho$ & coverage & $<$0.999 & calibrated & V fails & strict & V fails & abstention", rows)
    KEY["E7.1"] = {"cells": int(len(b)), "min_coverage": float(b.cov_joint.min()), "cells_cov_hi_below": int((b.cov_joint_hi < 0.999).sum()),
                   "min_cov_rho": float(b.cov_rho.min()), "min_cov_a0": float(b.cov_a0.min()),
                   "p_bb_V_fail": int((~b.p_bb_V).sum()), "p_bb_rmax": float(b.p_bb_rmax.max()),
                   "p_bb_cond_V_fail": int((~b.p_bb_cond_V).sum()), "p_bb_cond_rmax": float(b.p_bb_cond_rmax.max()),
                   "p_cal_cond_V_fail": int((~b.p_cal_cond_V).sum()), "p_cal_cond_rmax": float(b.p_cal_cond_rmax.max()),
                   "p_cal_cond_V_fail_cells": b[~b.p_cal_cond_V].cell.tolist(), "p_cal_joint_rmax_at_cond_fail": float(b[~b.p_cal_cond_V].p_cal_joint_rmax.max()) if (~b.p_cal_cond_V).any() else None,
                   "p_cal_V_fail": int((~b.p_cal_V).sum()), "p_cal_rmax": float(b.p_cal_rmax.max()),
                   "p_cal_V_fail_cells": b[~b.p_cal_V].cell.tolist(), "abstention_max": float(b.abstention.max()),
                   "p_raw_r005_max": float(b.p_raw_r005.max()), "rho_hat_mean_at_098": float(b[b.rho == 0.98].rho_hat_mean.mean())}
# ----------------------------------------------------------------------------- E7.2(a) absolute test
a = csv("e7_2a_abs")
if a is not None:
    a = vb(a, VCOLS); feas = a[~a.infeasible]
    rows = []
    for m in ABSMECH:
        g = feas[feas.mech == m]
        if not len(g):
            continue
        cells = []
        for tau in (0.6, 0.7, 0.8):
            h = g[np.isclose(g.tau, tau)]
            cells.append("--" if not len(h) else f"{f(h.p_abs_raw_rmax.max(), 2)} / {f(h.p_abs_cal_rmax.max(), 2)} ({int((~h.p_abs_cal_V).sum())})")
        rows.append(ABSMECH[m] + " & " + " & ".join(cells))
    table("Absolute-adequacy test with the candidate exactly at the requirement (E7.2a; 60{,}000 replicates per cell; six designs). Entries: largest actual-to-nominal ratio over the levels $0.05/j$ and the designs, raw / calibrated (number of designs in which the calibrated test fails criterion V). Floor-mass cells at $\\tau=0.60$ are omitted as implausible.",
          "tab:s14abs", "lccc", r"Mechanism & $\tau=0.60$ & $\tau=0.70$ & $\tau=0.80$", rows)
    KEY["E7.2a"] = {"cells": int(len(feas)), "omitted": int(a.infeasible.sum()), "raw_rmax_G": float(feas[feas.mech == "binormal_gauss"].p_abs_raw_rmax.max()),
                    "cal_rmax_G": float(feas[feas.mech == "binormal_gauss"].p_abs_cal_rmax.max()),
                    "cal_V_fail_G": int((~feas[feas.mech == "binormal_gauss"].p_abs_cal_V).sum()),
                    "cal_V_fail_by_mech": {m: int((~feas[feas.mech == m].p_abs_cal_V).sum()) for m in sorted(feas.mech.unique())},
                    "cal_rmax_by_mech": {m: float(feas[feas.mech == m].p_abs_cal_rmax.max()) for m in sorted(feas.mech.unique())},
                    "raw_rmax_by_mech": {m: float(feas[feas.mech == m].p_abs_raw_rmax.max()) for m in sorted(feas.mech.unique())}}
# ----------------------------------------------------------------------------- E7.2(b) joint claims
j = csv("e7_2b_joint")
if j is not None:
    p6 = j[j.policy == "P6_cal_holm_abs"]
    rows = []
    for m in ABSMECH:
        g = p6[p6.mech == m]
        if not len(g):
            continue
        ab = g[g.config == "all_abs_boundary"]; one = g[g.config == "one_abs_boundary"]
        rows.append(f"{MECH[m]} & {f(ab.fwer_joint.max())} & {f(one.fwer_joint.max())} & {int((g.fwer_joint > 0.05).sum())} & "
                    f"{int((~g.F_joint_ok).sum())} & {f(one.power_joint.mean())}")
    table("Error of joint claims (E7.2b; 20{,}000 replicates per cell; 12 cells per mechanism: two designs, $K\\in\\{3,5,10\\}$, two configurations). Sites at the adequacy boundary have candidate AUROC exactly 0.70 and are non-inferior; adequate sites have candidate AUROC 0.80. Entries: largest joint-claim FWER of the joint rule when all sites, or one site, are at the boundary; cells with FWER above 0.05; cells failing criterion F; mean release rate at adequate sites (one-boundary configurations).",
          "tab:s14joint", "lccccc", r"Mechanism & all at boundary & one at boundary & $>$0.05 & F fails & release rate, adequate", rows)
    KEY["E7.2b"] = {"cells": int(p6.cell.nunique()), "max_fwer_joint": float(p6.fwer_joint.max()), "cells_above": int((p6.fwer_joint > 0.05).sum()),
                    "F_fail": int((~p6.F_joint_ok).sum()), "F_fail_by_mech": {m: int((~p6[p6.mech == m].F_joint_ok).sum()) for m in sorted(p6.mech.unique())},
                    "max_by_mech": {m: float(p6[p6.mech == m].fwer_joint.max()) for m in sorted(p6.mech.unique())},
                    "P5_ni_release_at_boundary_max": float(j[(j.policy == "P5_cal_holm") & (j.config == "all_abs_boundary")].fwer_joint.max())}
# ----------------------------------------------------------------------------- E7.3(a) upper corner (with G from E7.1)
c = csv("e7_3a_corner")
if c is not None:
    c = vb(c, VCOLS); c = c[~c.infeasible]
    g0 = b[b.a0.isin([0.78, 0.92, 0.94]) & b.rho.isin([0.96, 0.98]) & b.design.isin(["15x32", "17x76", "25x75", "50x150"])].copy() if b is not None else None
    allc = pd.concat([g0, c]) if g0 is not None else c
    rows = []
    for m in MECH:
        g = allc[allc.mech == m]
        if not len(g):
            continue
        rows.append(f"{MECH[m]} & {len(g)} & {f(g.p_raw_r005.median(), 2)}/{f(g.p_raw_r005.max(), 2)} & {f(g.p_cal_r005.median(), 2)}/{f(g.p_cal_r005.max(), 2)} & "
                    f"{int((~g.p_cal_V).sum())}/{int((~g.p_cal_cond_V).sum())} & {f(g.p_bb_rmax.max(), 2)} & {int((~g.p_bb_V).sum())}/{int((~g.p_bb_cond_V).sum())} & {f(g.abstention.max(), 3)}")
    table("Upper corner of the calibrated range (E7.3a; $A_0\\in\\{0.78,0.92,0.94\\}$, $\\rho\\in\\{0.96,0.98\\}$, four designs; 60{,}000 replicates per cell; calibration-family rows from E7.1 at the same points). Raw and calibrated: ratios at the ten-site Holm level 0.005 (median/maximum over cells). Strict: largest ratio over the levels $0.05/j$. V fails: cells failing criterion V over all replicates / among replicates in which calibration is available. Abstention: largest rate of calibration not available.",
          "tab:s14corner", "lrcccccc", r"Mechanism & cells & raw & calibrated & V fails & strict & V fails & abstention", rows)
    KEY["E7.3a"] = {"cells": int(len(c)), "omitted": None, "cal_V_fail_by_mech": {m: int((~allc[allc.mech == m].p_cal_V).sum()) for m in sorted(allc.mech.unique())},
                    "cal_r005_max_by_mech": {m: float(allc[allc.mech == m].p_cal_r005.max()) for m in sorted(allc.mech.unique())},
                    "raw_r005_max_by_mech": {m: float(allc[allc.mech == m].p_raw_r005.max()) for m in sorted(allc.mech.unique())},
                    "bb_V_fail_total": int((~allc.p_bb_V).sum()), "bb_cond_V_fail_total": int((~allc.p_bb_cond_V).sum()),
                    "bb_cond_rmax": float(allc.p_bb_cond_rmax.max()), "bb_rmax": float(allc.p_bb_rmax.max()),
                    "bb_V_fail_by_mech": {m: int((~allc[allc.mech == m].p_bb_V).sum()) for m in sorted(allc.mech.unique())},
                    "cal_cond_V_fail_by_mech": {m: int((~allc[allc.mech == m].p_cal_cond_V).sum()) for m in sorted(allc.mech.unique())},
                    "abstention_max": float(allc.abstention.max())}
# ----------------------------------------------------------------------------- E7.3(b) and E7.4(b) families
fam = csv("e7_3b_family")
FP = [("P3_holm", "Holm"), ("P4_holm_025", "Original"), ("P2c_bonf_cal", "Bonf.-c"), ("P5_cal_holm", "Calibrated"), ("P5m_cal_holm_abstain_in_m", "P5m"),
      ("P5s_bb_holm", "Strict")]
if fam is not None:
    rows = []
    for (a0, rho) in ((0.78, 0.92), (0.92, 0.98)):
        for m in MECH:
            g = fam[(fam.mech == m) & np.isclose(fam.a0, a0) & np.isclose(fam.rho, rho)]
            if not len(g):
                continue
            p5 = g[g.policy == "P5_cal_holm"]
            a2 = p5.dropna(subset=["A2_diff"])
            rows.append(f"({a0:.2f}, {rho:.2f}) & {MECH[m]} & " + " & ".join(f(g[g.policy == p].fwer.max()) for p, _ in FP)
                        + f" & {int((p5.fwer > 0.05).sum())} & {int((~p5.F_ok).sum())} & {int(a2.A2_contradicted.astype(bool).sum())}")
    table("Off-grid stress families (E7.3b; 20{,}000 replicates per cell; eight cells per row: two designs, $K\\in\\{5,10\\}$, all sites at the margin or half strictly inferior). Entries: largest FWER over the cells; for the calibrated rule, cells with FWER above 0.05, cells failing criterion F, and cells in which assumption A2 is contradicted.",
          "tab:s14fam", "llccccccccc", r"$(A_0,\rho)$ & Mechanism & " + " & ".join(l for _, l in FP) + r" & $>$0.05 & F fails & A2", rows, size="tiny", sep="2.2pt")
    p5 = fam[fam.policy == "P5_cal_holm"]; shape = p5.mech.isin(["uneq_var_b0.6", "crossing_roc"])
    KEY["E7.3b"] = {"cells": int(fam.cell.nunique()), "P5_max_nonshape": float(p5[~shape].fwer.max()), "P5_max_shape": float(p5[shape].fwer.max()),
                    "P5_above_nonshape": int((p5[~shape].fwer > 0.05).sum()), "P5_F_fail_nonshape": int((~p5[~shape].F_ok).sum()),
                    "P5_above_shape": int((p5[shape].fwer > 0.05).sum()), "P5_F_fail_shape": int((~p5[shape].F_ok).sum()),
                    "P5_max_G": float(p5[p5.mech == "binormal_gauss"].fwer.max()),
                    "P4_max_G": float(fam[(fam.policy == "P4_holm_025") & (fam.mech == "binormal_gauss")].fwer.max()),
                    "P4_max_all": float(fam[fam.policy == "P4_holm_025"].fwer.max()),
                    "P3_max_all": float(fam[fam.policy == "P3_holm"].fwer.max()),
                    "P5s_max_all": float(fam[fam.policy == "P5s_bb_holm"].fwer.max()),
                    "P5m_max_nonshape": float(fam[(fam.policy == "P5m_cal_holm_abstain_in_m") & ~fam.mech.isin(["uneq_var_b0.6", "crossing_roc"])].fwer.max()),
                    "A2_contradicted": int(p5.dropna(subset=["A2_diff"]).A2_contradicted.astype(bool).sum()),
                    "A2_cells": int(p5.A2_diff.notna().sum()), "A2_max_z": float((p5.A2_diff / p5.A2_se).max()),
                    "P5_max_by_mech_point": {f"{m}@{a0}": float(g.fwer.max()) for (m, a0), g in p5.groupby(["mech", "a0"])}}
f4 = csv("e7_4b_family")
if f4 is not None:
    rows = []
    for (m, a0, rho, dsg, K), g in f4.groupby(["mech", "a0", "rho", "design", "K"], sort=False):
        rows.append(f"{MECH[m]} & ({a0:.2f}, {rho:.2f}) & ${dsg.replace('x', '{\\times}')}$ & {K} & " + " & ".join(f(g[g.policy == p].fwer.max()) for p, _ in FP))
    table("Families at the worst calibrated component cells and at the original stress values (E7.4b; all sites at the margin; 20{,}000 replicates per cell): FWER.",
          "tab:s14worst", "llccrcccccc", r"Mechanism & $(A_0,\rho)$ & Design & $K$ & " + " & ".join(l for _, l in FP), rows)
    p5 = f4[f4.policy == "P5_cal_holm"]
    KEY["E7.4b"] = {"P5_max": float(p5.fwer.max()), "P5_above": int((p5.fwer > 0.05).sum()), "P5_F_fail": int((~p5.F_ok).sum()),
                    "P4_max": float(f4[f4.policy == "P4_holm_025"].fwer.max()), "P5_max_by_mech": {m: float(g.fwer.max()) for m, g in p5.groupby("mech")}}
# ----------------------------------------------------------------------------- E7.4(a) class-specific dependence
d4 = csv("e7_4a_classdep")
if d4 is not None:
    d4 = vb(d4, VCOLS)
    rows = []
    for (gap, rho), g in d4.groupby(["gap", "rho"]):
        rows.append(f"{gap:.1f} & {rho:.2f} & {f(g.p_raw_r005.max(), 2)} & {f(g.p_cal_r025.max(), 2)} & {f(g.p_cal_r005.max(), 2)} & {f(g.p_cal_rmax.max(), 2)} & "
                    f"{int((~g.p_cal_V).sum())}/{int((~g.p_cal_cond_V).sum())} & {f(g.p_bb_rmax.max(), 2)}")
    table("Class-specific dependence (E7.4a): correlation $\\rho$ in negatives and $\\rho-g$ in positives; three designs and $A_0\\in\\{0.55,0.62,0.70\\}$ per row (nine cells; 60{,}000 replicates each). Largest actual-to-nominal ratios; V fails: cells in which the calibrated test fails criterion V over all replicates / among tested replicates.",
          "tab:s14classdep", "rrcccccc", r"$g$ & $\rho$ & raw, 0.005 & calibrated, 0.025 & calibrated, 0.005 & calibrated, max & V fails & strict, max", rows)
    KEY["E7.4a"] = {"V_fail_by_gap": {str(k): int((~g.p_cal_V).sum()) for k, g in d4.groupby("gap")},
                    "cond_V_fail_by_gap": {str(k): int((~g.p_cal_cond_V).sum()) for k, g in d4.groupby("gap")},
                    "bb_rmax": float(d4.p_bb_rmax.max()),
                    "cal_rmax_by_gap": {str(k): float(g.p_cal_rmax.max()) for k, g in d4.groupby("gap")}}
# ----------------------------------------------------------------------------- E7.5 misspecified boundary nulls
s5 = csv("e7_5_scenarios")
SP = [("P1_local", "Local"), ("P2_bonf", "Bonf."), ("P2c_bonf_cal", "Bonf.-c"), ("P3_holm", "Holm"), ("P4_holm_025", "Orig."), ("P5_cal_holm", "Cal."),
      ("P5m_cal_holm_abstain_in_m", "P5m"), ("P5s_bb_holm", "Strict")]
if s5 is not None:
    rows = []
    for sc, g in s5.groupby("scenario", sort=False):
        g = g.set_index("policy")
        rows.append(sc.replace("_", r"\_") + " & " + " & ".join(f(g.loc[p, "FWER"]) for p, _ in SP) + f" & {f(g.loc['P6_cal_holm_abs', 'joint_fwer'])}")
    table("Misspecified replicates of the scenarios with true nulls at the margin (E7.5; 10{,}000 replicates each): FWER. Joint: joint-claim FWER of the joint rule.",
          "tab:s14mis", "l" + "c" * (len(SP) + 1), "Scenario & " + " & ".join(l for _, l in SP) + " & Joint", rows, size="tiny", sep="2.0pt")
    p5 = s5[s5.policy == "P5_cal_holm"]
    KEY["E7.5"] = {"scenarios": int(s5.scenario.nunique()), **{f"{p}_above": int((s5[s5.policy == p].FWER > 0.05).sum()) for p, _ in SP},
                   **{f"{p}_max": float(s5[s5.policy == p].FWER.max()) for p, _ in SP},
                   **{f"{p}_lo_above": int((s5[s5.policy == p].FWER_lo > 0.05).sum()) for p, _ in SP},
                   "P5_above_list": p5[p5.FWER > 0.05].scenario.tolist(), "P6_joint_max": float(s5[s5.policy == "P6_cal_holm_abs"].joint_fwer.max())}
# ----------------------------------------------------------------------------- E7.6 frontier
fb = js("e7_6_replay_e4", "frontier_bootstrap.json")
if fb is not None:
    procs, al = fb["procedures"], fb["alphas"]
    i5, a05 = procs.index("P5_cal_holm"), al.index(0.05)
    t_p5 = fb["risk"][i5][a05]
    lab = {"P1_local": "Local NI", "P1c_local_cal": "Local NI, calibrated", "P2_bonf": "Bonferroni", "P2c_bonf_cal": "Bonferroni, calibrated",
           "P3_holm": "Holm", "P5_cal_holm": "Calibrated Holm", "P5s_bb_holm": "Strict calibrated"}
    rows = []
    for i, p in enumerate(procs):
        bp, cb = fb["point"]["t0.05"]["benefit"][p], fb["ci_benefit"]["t0.05"][p]
        r = f"{lab[p]} & {f(fb['risk'][i][a05])} & {f(bp)} ({f(cb[0])}--{f(cb[1])})"
        if p == "P5_cal_holm":
            r += " & -- & -- & -- & --"
        else:
            d, ci, lo = fb["point"]["t0.05"]["P5_minus"][p], fb["ci"]["t0.05"][p], fb["loso"]["t0.05"][p]
            d2, ci2 = fb["point"]["t_P5"]["P5_minus"][p], fb["ci"]["t_P5"][p]
            r += (f" & {d:+.3f} ({ci[0]:+.3f} to {ci[1]:+.3f}) & {lo['min']:+.3f} to {lo['max']:+.3f} & {lo['without_D6']:+.3f}"
                  f" & {d2:+.3f} ({ci2[0]:+.3f} to {ci2[1]:+.3f})")
        rows.append(r)
    table(f"Risk-matched frontier with calibrated comparators and uncertainty (E7.6; replay of the 24 main scenarios, all verified; 19 nominal levels; 2{{,}}000 bootstrap resamples). Risk: worst-case FWER at the nominal level 0.05. $B(0.05)$: mean AUROC-improving release rate interpolated at a worst-case FWER of 0.05 (95\\% bootstrap interval). Contrasts: calibrated Holm minus the procedure at matched risk 0.05, its range over the 24 leave-one-scenario-out analyses, the value without the high-dependence scenario D6, and the contrast at the risk of calibrated Holm at 0.05 ({t_p5:.4f}), the comparison reported in the first revision.",
          "tab:s14front", "lcccccc", r"Procedure & risk at 0.05 & $B(0.05)$ & P5 $-$ procedure & leave-one-out & without D6 & at P5's risk", rows, size="tiny", sep="2.0pt")
    sel = [0.0025, 0.005, 0.01, 0.025, 0.05, 0.10, 0.20]
    rows = [lab[p] + " & " + " & ".join(f"{fb['risk'][i][al.index(a)]:.3f} / {fb['benefit'][i][al.index(a)]:.3f}" for a in sel) for i, p in enumerate(procs)]
    table("Extended frontier (E7.6): worst-case FWER over the 24 main scenarios / mean AUROC-improving release rate, at selected nominal levels.",
          "tab:s14frontlev", "l" + "c" * len(sel), "Procedure & " + " & ".join(f"{a:g}" for a in sel), rows, size="tiny", sep="2.0pt")
    KEY["E7.6"] = {"verified": sum(fb["verified"].values()), "n": len(fb["verified"]), "t_P5": t_p5, "n_boot": fb["n_boot"],
                   "B": {p: fb["point"]["t0.05"]["benefit"][p] for p in procs}, "B_ci": {p: fb["ci_benefit"]["t0.05"][p][:2] for p in procs},
                   "contrast": {p: fb["point"]["t0.05"]["P5_minus"][p] for p in procs if p != "P5_cal_holm"},
                   "contrast_ci": {p: fb["ci"]["t0.05"][p][:2] for p in procs if p != "P5_cal_holm"},
                   "loso": {p: fb["loso"]["t0.05"][p] for p in procs if p != "P5_cal_holm"},
                   "B_tP5": {p: fb["point"]["t_P5"]["benefit"][p] for p in procs},
                   "contrast_tP5": {p: fb["point"]["t_P5"]["P5_minus"][p] for p in procs if p != "P5_cal_holm"},
                   "contrast_tP5_ci": {p: fb["ci"]["t_P5"][p][:2] for p in procs if p != "P5_cal_holm"},
                   "risk_005": {p: fb["risk"][i][a05] for i, p in enumerate(procs)}}
r6 = csv("e7_6_replay_e4")
if r6 is not None:
    p6 = r6[r6.policy == "P6_cal_holm_abs"]
    KEY["E7.6_joint"] = {"P6_joint_fwer_max": float(p6.joint_fwer.max()), "P6_joint_above": int((p6.joint_fwer > 0.05).sum()),
                         "P6_joint_worst": p6.loc[p6.joint_fwer.idxmax(), "scenario"]}
    KEY["E7.6_P5m"] = {"max_FWER": float(r6[r6.policy == "P5m_cal_holm_abstain_in_m"].FWER.max()),
                       "total_beneficial": float(r6[r6.policy == "P5m_cal_holm_abstain_in_m"].beneficial.sum()),
                       "total_beneficial_P5": float(r6[r6.policy == "P5_cal_holm"].beneficial.sum())}
# ----------------------------------------------------------------------------- E7.7 paired power
s7 = js("summary", "e7_summary_partial.json")
if s7 is not None and "E7.7" in s7:
    plab = {"P5_cal_holm-P4_holm_025": "Calibrated Holm $-$ original rule", "P5_cal_holm-P2c_bonf_cal": "Calibrated Holm $-$ calibrated Bonferroni",
            "P5s_bb_holm-P4_holm_025": "Strict calibrated $-$ original rule"}
    rows = [f"{plab[k]} & {v['mean']:+.4f} & {v['se']:.4f} & {v['min']:+.4f} to {v['max']:+.4f} & {v['n_cells']}" for k, v in s7["E7.7"].items()]
    table("Paired per-site power differences on the 24 power cells of the original grid (E7.7; replay of E3, every cell verified). Mean over cells of the per-replicate paired difference, its Monte Carlo SE ($\\sqrt{\\sum \\mathrm{SE}^2}/24$; cells are independent), and the range over cells.",
          "tab:s14power", "lcccc", r"Contrast & mean & SE & range over cells & cells", rows)
    KEY["E7.7"] = s7["E7.7"]
# ----------------------------------------------------------------------------- E7.8 critical margins
m8 = js("e7_8_margins", "e7_8_critical_margins.json")
if m8 is not None:
    def iv(c):
        if c["interval"] is None:
            return "none $\\le$0.10"
        lo, hi = c["interval"]
        return f"({lo:.3f}, {hi:.3f}]" + ("" if c["monotone"] else "$^\\ast$")
    rows = []
    for fed, v in m8["by_federation"].items():
        for s in v["sites"]:
            cm = v["critical_margin"]
            rows.append(f"{fed} & {s} & {iv(cm['P4_holm_025_raw'][s])} & {iv(cm['P5_cal_holm'][s])} & {iv(cm['P1c_local_cal'][s])} & {iv(cm['P2c_bonf_cal'][s])}")
    table("Critical margins (E7.8): the margin interval $(\\delta_{j-1},\\delta_j]$ on the grid $0.005,0.010,\\dots,0.100$ in which each rule's decision changes from keep to release. Calibrated decisions use margin-specific tables. $^\\ast$: decision path not monotone in $\\delta$.",
          "tab:s14crit", "llcccc", r"Data & Site & original (Holm 0.025, raw) & calibrated Holm & calibrated, unadjusted & calibrated Bonferroni", rows)
    KEY["E7.8"] = {"check": m8["check_delta_0.05"], "critical": {fed: v["critical_margin"] for fed, v in m8["by_federation"].items()}}
# ----------------------------------------------------------------------------- E7.9 cholesterol
h9 = js("e7_9_heart_chol", "e7_9_heart_chol.json")
if h9 is not None:
    e5 = json.load(open(P.legacy("07_CLINICAL_VALIDATION", "fed_heart_disease", "results", "e5_heart_main.json")))
    e5r = json.load(open(P.legacy("07_CLINICAL_VALIDATION", "fed_heart_disease", "results", "e5_heart_resplits.json")))
    rows = []
    for name, off, rs in (("E5 (as analysed)", e5, e5r), ("Cholesterol 0 imputed", h9["impute"]["official_split"], h9["impute"]["resplits"]),
                          ("Cholesterol removed", h9["drop"]["official_split"], h9["drop"]["resplits"])):
        pol = off["policies"]; el = pol["_eligible_sites"]
        for s in off["sites"]:
            if s["screen"] != "ELIGIBLE":
                continue
            i = el.index(s["site"])
            dec = "".join("R" if pol[p][i] else "K" for p in ("P4_holm_025", "P5_cal_holm", "P5s_bb_holm", "P6_cal_holm_abs"))
            q = rs["delta_quantiles"][s["site"]]
            rows.append(f"{name} & {s['site']} & {s['auc_incumbent']:.3f} & {s['auc_candidate']:.3f} & {s['delta']:+.3f} & {s['p_cal']:.4f} & {dec} & "
                        f"{rs['release_frequency']['P5_cal_holm'][s['site']]:.2f} & {q[2]:+.3f} ({q[0]:+.3f} to {q[4]:+.3f})")
    table("Fed-Heart-Disease with cholesterol recorded as 0 treated as missing (E7.9). Official split: AUROCs, difference, calibrated p-value and decisions of the original, calibrated, strict and joint rules (R release, K keep). Resplits (200): release frequency of the calibrated rule, and median AUROC difference (5th to 95th percentile).",
          "tab:s14chol", "llccccccc", r"Analysis & Site & incumbent & candidate & $\hat\Delta$ & $p^{\mathrm{cal}}$ & O/C/S/J & release freq. & resplit $\hat\Delta$", rows, size="tiny", sep="2.0pt")
    KEY["E7.9"] = {"chol_zero": h9["chol_zero_counts_official_split"], "imputed_value": h9["impute"]["official_split"]["imputed_value"]}
open(TEX, "w").write("\n".join(out) + "\n")
json.dump(KEY, open(os.path.join(SUM, "e7_key_numbers.json"), "w"), indent=1, default=float)
print("tables:", sum(1 for x in out if x.startswith(r"\begin{table}")), "->", TEX)
