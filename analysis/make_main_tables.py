"""Main-text Tables 2-4 of the revised manuscript, generated from archived results only (no new computation of
statistics; selection, summation and formatting only).

Table 2  family-wise error in direct multi-site simulation   e3_family_cells.csv; e7_3b_family.csv; e7_4b_family.csv
Table 3  decision quality of the main policies (24 scenarios) e4_metrics_long.csv; frontier_bootstrap.json
Table 4  PI-CAI reserve: original cohort and complete reserve e6_picai_aggregate.json; full_reserve_aggregate.json
Also writes main_table_values.json (every number printed in Tables 2-4) for the claims check.
Usage: python3 -I make_main_tables.py
"""
import json
import os

import pandas as pd

from sitecal import paths as P  # noqa: E402
SEC = P.outdir("01_REVISED_MANUSCRIPT", "sections")
VAL = {}


def j(*p):
    return json.load(open(P.legacy(*p)))


# ------------------------------------------------------------------------------------------------ Table 2
d = pd.read_csv(P.legacy("06_ROBUSTNESS_VALIDATION", "e3_family_cells.csv"))
f3 = pd.read_csv(P.legacy("12_E7_POST_REVIEW", "summary", "e7_3b_family.csv"))
f4 = pd.read_csv(P.legacy("12_E7_POST_REVIEW", "summary", "e7_4b_family.csv"))
shape = {"uneq_var_b0.6", "crossing_roc"}
c = d.block == "c_mechanism_stress"
sets = [("At the values used to build the calibration tables", None),
        ("Original grid (60)", d[d.block == "a_original_grid"]),
        ("Extended grid (48)", d[d.block == "b_fresh_eligible"]),
        ("Stress, binormal model (4)", d[c & (d.mech == "binormal_gauss")]),
        ("Stress, other mechanisms (24)", d[c & ~d.mech.isin(shape | {"binormal_gauss"})]),
        ("Stress, ROC-shape departures (8)", d[c & d.mech.isin(shape)]),
        ("Between those values", None),
        ("Stress, binormal model (16)", f3[f3.mech == "binormal_gauss"]),
        ("Stress, other mechanisms (96)", f3[~f3.mech.isin(shape | {"binormal_gauss"})]),
        ("Stress, ROC-shape departures (32)", f3[f3.mech.isin(shape)]),
        ("Least favourable settings (12)", f4)]
pols = [("P1_local", "Local"), ("P2_bonf", "Bonferroni"), ("P3_holm", "Holm"), ("P4_holm_025", "Holm 0.025"),
        ("P5_cal_holm", "Calibrated Holm")]
VAL["table2"] = {}
lines = []
for name, g in sets:
    if g is None:
        lines.append(r"\multicolumn{6}{@{}l}{\emph{" + name + r"}}\\")
        continue
    cells = []
    for p, _ in pols:
        gg = g[g.policy == p]
        cells.append(f"{gg.fwer.max():.3f} ({int((gg.fwer > 0.05).sum())})")
        VAL["table2"][f"{name}|{p}"] = [round(float(gg.fwer.max()), 3), int((gg.fwer > 0.05).sum())]
    lines.append(name + " & " + " & ".join(cells) + r" \\")
a = d[(d.block == "a_original_grid") & d.power.notna()]
b = d[(d.block == "b_fresh_eligible") & d.power.notna()]
pw = " & ".join(f"{a[a.policy == p].power.mean():.3f}" for p, _ in pols)
pw2 = " & ".join(f"{b[b.policy == p].power.mean():.3f}" for p, _ in pols)
VAL["table2"]["power_original"] = {p: round(float(a[a.policy == p].power.mean()), 3) for p, _ in pols}
VAL["table2"]["power_extended"] = {p: round(float(b[b.policy == p].power.mean()), 3) for p, _ in pols}
open(os.path.join(SEC, "table_fwer.tex"), "w").write(r"""\begin{table}[htbp]
\caption{Family-wise error rate (FWER) in direct multi-site simulation (20{,}000 replicates per setting): largest FWER in each set of settings (number above 0.05). Local: each site tested at 0.05 without multiplicity adjustment. First block: incumbent AUROC and correlation at values used to build the calibration tables; second block: values between them. ROC-shape departures: binormal slope 0.6 in both models, or 0.7 for the candidate and 1.3 for the incumbent (crossing curves). Other mechanisms: class-specific correlation, copulas, ties, case mix, heavy tails, resampled real scores. Least favourable settings: class-specific correlation and case mix at their worst single-site parameters. Power: mean at sites with a true AUROC gain of 0.05. Holm 0.025: the original fixed-level procedure. Details: Supplementary Section~S6.}
\label{tab:fwer}
\centering\scriptsize\setlength{\tabcolsep}{3.2pt}
\begin{tabular}{@{}lccccc@{}}
\toprule
Settings (number) & """ + " & ".join(l for _, l in pols) + r""" \\
\midrule
""" + "\n".join(lines) + r"""
\midrule
Mean power, original grid (24) & """ + pw + r""" \\
Mean power, extended grid (24) & """ + pw2 + r""" \\
\bottomrule
\end{tabular}
\end{table}
""")

# ------------------------------------------------------------------------------------------------ Table 3
e4 = pd.read_csv(P.legacy("05_POLICY_BENCHMARK", "e4_metrics_long.csv"))
core = e4[e4.family.isin(["original", "new"])]
assert core.scenario.nunique() == 24
fb = j("12_E7_POST_REVIEW", "e7_6_replay_e4", "frontier_bootstrap.json")
rows3 = [("P1_local", "Local test"), ("P1c_local_cal", "Local, calibrated"),
         ("P2_bonf", "Bonferroni"), ("P2c_bonf_cal", "Bonferroni, calibrated"),
         ("P3_holm", "Holm"), ("P4_holm_025", "Holm at 0.025"),
         ("P5_cal_holm", r"\textbf{Calibrated Holm}"), ("P6_cal_holm_abs", r"\quad + requirement $\tau=0.70$"),
         ("P0a_allsites_matched", "All sites must pass"), ("PG_pooled", "Pooled test")]
VAL["table3"] = {}
RAW3 = {}
lines = []
for p, lab in rows3:
    g = core[core.policy == p]
    n_over, mx = int((g.FWER > 0.05).sum()), float(g.FWER.max())
    err, imp, mis, inad = (float(g.E_erroneous_releases.sum()), float(g.E_beneficial_releases.sum()),
                           float(g.E_missed_beneficial.sum()), float(g.E_inadequate_releases.sum()))
    if p in fb["procedures"]:
        bp, cb = fb["point"]["t0.05"]["benefit"][p], fb["ci_benefit"]["t0.05"][p]
        bm = f"{bp:.3f} ({cb[0]:.3f}, {cb[1]:.3f})"
    else:
        bp, cb, bm = None, None, "--"
    VAL["table3"][p] = {"n_over": n_over, "max_fwer": round(mx, 3), "erroneous": round(err, 2), "improving": round(imp, 1),
                        "missed": round(mis, 1), "inadequate": round(inad, 2),
                        "B005": None if bp is None else round(bp, 3), "B005_ci": None if cb is None else [round(cb[0], 3), round(cb[1], 3)]}
    RAW3[p] = (n_over, mx, err, imp, mis)
    mxs = "$<$0.001" if mx < 0.0005 else f"{mx:.3f}"
    lines.append(f"{lab} & {n_over} & {mxs} & {err:.2f} & {imp:.1f} & {mis:.1f} & {inad:.2f} & {bm}" + r" \\")
    if p in ("P1c_local_cal", "P2c_bonf_cal", "P4_holm_025"):
        lines.append(r"\addlinespace[1pt]")
# consistency with Supplementary Table S7 (all policies), which the Supplement generator prints from the same file
s7 = {"P5_cal_holm": (0, 0.0473, 0.178, 19.58, 23.42), "P2c_bonf_cal": (0, 0.0473, 0.136, 18.26, 24.74),
      "P3_holm": (3, 0.0937, 0.305, 21.37, 21.63), "PG_pooled": (11, 1.0, 14.909, 39.37, 3.63)}
for p, (n, mx, er, im, mi) in s7.items():
    r = RAW3[p]                                          # unrounded sums against the printed Table S7 values
    assert r[0] == n and abs(r[1] - mx) < 6e-5 and abs(r[2] - er) < 6e-4 and abs(r[3] - im) < 6e-3 and abs(r[4] - mi) < 6e-3, (p, r)
n_improvable = float((core[core.policy == "P5_cal_holm"].E_beneficial_releases + core[core.policy == "P5_cal_holm"].E_missed_beneficial).sum())
VAL["table3"]["n_improvable_sites"] = round(n_improvable, 1)
open(os.path.join(SEC, "table_policies.tex"), "w").write(r"""\begin{table}[htbp]
\caption{Error control and decision quality over 24 simulated federations (10{,}000 replicates each, all policies on the same data). FWER: number of federations above 0.05, and maximum. Expected releases summed over the federations: erroneous (true AUROC difference $\le-\delta$), AUROC-improving (true difference $>0$; """ + f"{n_improvable:.0f}" + r""" such sites), missed improvements (improving + missed = """ + f"{n_improvable:.0f}" + r"""), and releases of candidates whose true AUROC is below 0.70. Rate at matched risk: AUROC-improving release rate when each procedure's level is set so that its worst FWER is 0.05 (95\% bootstrap interval), that is, power at equal error. Tests are uncalibrated unless marked calibrated. Local test: each site at 0.05 without multiplicity adjustment. Holm at 0.025: the original fixed-level procedure. All sites must pass: release everywhere only if every site is testable and passes at 0.025. Pooled test: one test on the pooled patients of all sites, release everywhere if it passes. Seven further policies: Supplementary Section~S7.}
\label{tab:policies}
\centering\scriptsize\setlength{\tabcolsep}{3.4pt}
\begin{tabular}{@{}lccccccc@{}}
\toprule
 & \multicolumn{2}{c}{FWER} & \multicolumn{4}{c}{Expected releases (sum)} & Rate at \\
\cmidrule(lr){2-3}\cmidrule(lr){4-7}
Policy & $>$0.05 & max & erron. & improv. & missed & $<$0.70 & matched risk \\
\midrule
""" + "\n".join(lines) + r"""
\bottomrule
\end{tabular}
\end{table}
""")

# ------------------------------------------------------------------------------------------------ Table 4
if not P.have_picai("original_cohort/e6_picai_aggregate.json", "complete_reserve/full_reserve_aggregate.json"):
    P.skip_picai("Table 4 (PI-CAI reserve)", "original_cohort/e6_picai_aggregate.json", "complete_reserve/full_reserve_aggregate.json")
    json.dump(VAL, open(P.legacy("09_REPRODUCIBILITY", "main_table_values.json"), "w"), indent=1, default=float)
    raise SystemExit(0)
e6 = {s["site"]: s for s in j("07_CLINICAL_VALIDATION", "picai_aggregate", "e6_picai_aggregate.json")["sites"]}
fr = j("07_CLINICAL_VALIDATION", "picai_full_reserve", "aggregate", "full_reserve_aggregate.json")
# critical margins of calibrated Holm: margin-specific calibration, 0.001 steps
k6 = j("16_CLINICAL_AI_SPRINT", "k6_critical_margins", "k6_critical_margins.json")
crit140 = {k: v["critical"] for k, v in k6["original_140"]["critical_margin"]["P5_cal_holm"].items()}
crit203 = {k: v["critical"] for k, v in k6["complete_203"]["critical_margin"]["P5_cal_holm"].items()}
assert all(v["monotone"] for c in ("original_140", "complete_203") for v in k6[c]["critical_margin"]["P5_cal_holm"].values())
pol140 = j("07_CLINICAL_VALIDATION", "picai_aggregate", "e6_picai_aggregate.json")["policies_RUMC_PCNN"]


def ci(v, nd=2):
    return f"{v[0]:.{nd}f}--{v[1]:.{nd}f}"


def pv(x):
    return f"{x:.2g}"                                    # two significant figures


def mg(x):
    return f"{x:.3f}"                                     # calibrated critical margins lie on a 0.001 grid


def dec(released):
    return "R" if released else "K"


def taustar(t):
    return "$<$0.50" if t is None else f"{t:.2f}"


VAL["table4"] = {}
rows = []
for site in ("RUMC", "PCNN", "ZGT"):
    for cohort in ("original", "complete"):
        if site == "PCNN" and cohort == "complete":
            continue                                         # PCNN: the two cohorts are identical
        if site == "ZGT" and cohort == "original":
            rows.append(r"ZGT, original & 0/37 & \multicolumn{8}{l}{not estimable: no patient with cancer among the delineated cases} \\")
            continue
        if cohort == "original":
            e = e6[site]
            i = ["RUMC", "PCNN"].index(site)
            dO, dC, dJ = pol140["P4_holm_025"][i], pol140["P5_cal_holm"][i], pol140["P6_cal_holm_abs"][i]
            crit = crit140[site]
            dci = [e["delta"] - 1.959963984540054 * e["se_delta"], e["delta"] + 1.959963984540054 * e["se_delta"]]
        else:
            e = fr["sites"][site]
            dci = e.get("delta_ci95_wald")
            if e["screen"] == "ELIGIBLE":
                dO, dC, dJ = fr["policies"]["P4_holm_025"][site], fr["policies"]["P5_cal_holm"][site], fr["policies"]["P6_cal_holm_abs"][site]
                crit = crit203[site]
        lab = "original" if cohort == "original" else "complete"
        if site == "PCNN":
            lab = "both"
        base = f"{site}, {lab} & {e['n_pos']}/{e['n_neg']} & {e['auc_incumbent']:.2f} & {e['auc_candidate']:.2f} & ${e['delta']:+.3f}$ & "
        ci_line = (f" & & ({ci(e['auc_incumbent_ci95_logit'])}) & ({ci(e['auc_candidate_ci95_logit'])}) & "
                   f"(${dci[0]:+.3f}$, ${dci[1]:+.3f}$) & & & & & " + r"\\")
        rec = {"n": [e["n_pos"], e["n_neg"]], "auc_inc": round(e["auc_incumbent"], 2), "auc_inc_ci": [round(x, 2) for x in e["auc_incumbent_ci95_logit"]],
               "auc_cand": round(e["auc_candidate"], 2), "auc_cand_ci": [round(x, 2) for x in e["auc_candidate_ci95_logit"]],
               "delta": round(e["delta"], 3), "delta_ci": [round(x, 3) for x in dci]}
        if e["screen"] == "ELIGIBLE":
            assert e.get("inside_envelope", True) and -0.2 <= e["rho_hat_pooled_within_class"] <= 0.99
            base += f"{pv(e['p_raw'])}/{pv(e['p_cal'])} & {e['rho_hat_pooled_within_class']:.2f} & {dec(dO)}/{dec(dC)}/{dec(dJ)} & {mg(crit)} & {taustar(e['critical_tau_0025'])}" + r" \\"
            rec.update({"p_raw": e["p_raw"], "p_cal": e["p_cal"], "rho_hat": round(e["rho_hat_pooled_within_class"], 2), "decisions": [bool(dO), bool(dC), bool(dJ)],
                        "crit_margin_cal_holm": crit, "crit_tau": e["critical_tau_0025"]})
        else:
            base += f"-- & {e['rho_hat_pooled_within_class']:.2f} & " + r"U/U/U & -- & -- \\"
            rec.update({"screen": e["screen"]})
        VAL["table4"][f"{site}|{cohort}"] = rec
        rows.append(base)
        rows.append(ci_line)
    rows.append(r"\addlinespace[2pt]")
open(os.path.join(SEC, "table_picai.tex"), "w").write(r"""\begin{table}[htbp]
\caption{PI-CAI reserve: original cohort and complete reserve. Original: the cohort of the original analysis, restricted to cases with expert lesion delineations; its decisions under the original procedure were prespecified, all other entries are post hoc. Complete: all 203 reserve cases, scored with the same frozen models after the original results were known (post hoc). AUROC with 95\% logit-scale intervals; $\hat\Delta$: candidate minus incumbent; $p$: non-inferiority p-values at $\delta=0.05$, uncalibrated / calibrated. $\hat\rho$: within-class correlation of the two models' scores (Section~\ref{sec:calibration}), inside the calibration range ($-0.2$ to 0.99) at both tested sites; ZGT's is shown for reference. Decisions, in the order Holm at 0.025 (original procedure) / calibrated Holm / calibrated Holm with the illustrative requirement AUROC $>0.70$: R release, K keep; U: not tested (ZGT: no patient with cancer in the original cohort, 11 in the complete reserve). $\delta^\ast$: smallest margin at which calibrated Holm releases the site, with margin-specific calibration (0.001 steps; values below 0.02 lie below the margins at which calibration was evaluated and are indicative only; the original procedure's values are in Supplementary Section~S9). $\tau^\ast$: largest AUROC requirement shown (calibrated, one-sided 0.025). Details: Supplementary Section~S10.}
\label{tab:picai}
\centering\scriptsize\setlength{\tabcolsep}{1.5pt}
\resizebox{\textwidth}{!}{%
\begin{tabular}{@{}lccccccccc@{}}
\toprule
Site, cohort & $n_+/n_-$ & Incumbent & Candidate & $\hat\Delta$ & $p^{\mathrm{raw}}$/$p^{\mathrm{cal}}$ & $\hat\rho$ & Decision & $\delta^\ast$ & $\tau^\ast$ \\
\midrule
""" + "\n".join(rows[:-1]) + r"""
\bottomrule
\end{tabular}}
\end{table}
""")
json.dump(VAL, open(P.legacy("09_REPRODUCIBILITY", "main_table_values.json"), "w"), indent=1, default=float)
print(json.dumps(VAL["table3"], indent=0)[:1500])
print(json.dumps(VAL["table4"], indent=0))
