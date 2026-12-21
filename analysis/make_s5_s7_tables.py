"""Generate Supplement S5-S7 LaTeX (results tables) directly from the experiment outputs."""
import json, os
import numpy as np
import pandas as pd
from sitecal import paths as P  # noqa: E402
E2 = pd.read_csv(P.legacy("06_ROBUSTNESS_VALIDATION", "e2_validity_cells.csv"))
E3 = pd.read_csv(P.legacy("06_ROBUSTNESS_VALIDATION", "e3_family_cells.csv"))
E4 = pd.read_csv(P.legacy("05_POLICY_BENCHMARK", "e4_metrics_long.csv"))
FR = pd.read_csv(P.legacy("05_POLICY_BENCHMARK", "e4_frontier.csv"))
RR = pd.read_csv(P.legacy("05_POLICY_BENCHMARK", "e4_retention_reasons.csv"))
LAB = {"binormal_gauss": "Calibration family", "uneq_var_b0.6": "Unequal variance, $b=0.6$", "uneq_var_b1.5": "Unequal variance, $b=1.5$",
       "crossing_roc": "Crossing ROC curves", "class_rho_pos_low": "Lower dependence in positives", "class_rho_neg_low": "Lower dependence in negatives",
       "t3_copula": "Student-$t_3$ copula", "clayton": "Clayton (lower tail)", "clayton_survival": "Clayton (upper tail)",
       "ties_round20": "Ties: rounding", "floor_mass0.4": "Ties: floor mass", "mixture_casemix": "Case-mix mixture",
       "bi_t3": "Heavy-tailed classes", "plasmode_heart": "Empirical plasmode"}
POLNAME = {"P0a_allsites_matched": "All sites, matched (P0a)", "P0b_allsites_own": "All sites, own level (P0b)",
           "P0c_allsites_cal": "All sites, calibrated (P0c)", "PG_pooled": "Pooled gate (PG)", "P1_local": "Local NI (P1)",
           "P1c_local_cal": "Local NI, calibrated (P1c)", "P2_bonf": "Bonferroni (P2)", "P2c_bonf_cal": "Bonferroni, calibrated (P2c)",
           "P3_holm": "Holm 0.05 (P3)", "P4_holm_025": "Original rule (P4)", "P5_cal_holm": "Calibrated Holm (P5)",
           "P5s_bb_holm": "Strict calibrated (P5s)", "P5p_plugin_hat": "Plug-in without MC bound (P5p)",
           "P5e_envelope": "Maximum over calibrated range (P5e)", "P5t_t_ref": "Student-$t$ reference (P5t)",
           "P6_cal_holm_abs": "Joint, $\\tau=0.70$ (P6)"}
out = []
# ---------------- S5
e2 = E2[(~E2.infeasible) & (E2.mech != "monotone_logistic")]
out.append(r"""\section{Component validity map (full results)}
\label{sec:s5}
Each cell has 60{,}000 null replicates at the non-inferiority margin, at nuisance values off the calibration grid ($A_0\in\{0.62,0.78,0.88\}$, $\rho\in\{0.5,0.92\}$). Entries are actual-to-nominal rejection ratios at the Holm first-step levels for two sites (0.025) and ten sites (0.005), given as median and maximum over the cells of each mechanism. FWER$_{10}$ is the implied family-wise error for ten sites all at the margin (Proposition~1, independent sites). The monotone-transform check reproduced the calibration-family results exactly and is omitted. Eight floor-mass cells with $A_0=0.62$ are infeasible by construction. The upper corner of the calibrated range is covered by the post-review experiments in Section~\ref{sec:s14}.

\begin{table}[htbp]\centering\scriptsize\setlength{\tabcolsep}{2.5pt}
\caption{Component validity by mechanism (off-grid nuisance values).}
\begin{tabular}{@{}lrcccccccc@{}}\toprule
 & & \multicolumn{2}{c}{Raw DeLong} & \multicolumn{2}{c}{Calibrated} & \multicolumn{2}{c}{Strict} & \multicolumn{2}{c}{FWER$_{10}$}\\
\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(lr){9-10}
Mechanism & cells & 0.025 & 0.005 & 0.025 & 0.005 & 0.025 & 0.005 & original & calibrated\\\midrule""")
order = [k for k in LAB if k in set(e2.mech)]
for m in order:
    g = e2[e2.mech == m]
    f = lambda c: f"{g[c].median():.2f}/{g[c].max():.2f}"
    out.append(f"{LAB[m]} & {len(g)} & {f('p_raw_infl_2')} & {f('p_raw_infl_10')} & {f('p_cal_infl_2')} & {f('p_cal_infl_10')} & {f('p_bb_infl_2')} & {f('p_bb_infl_10')} & {g['fwer_P4_m10'].max():.3f} & {g['fwer_P5_m10'].max():.3f}\\\\")
out.append(r"""\bottomrule\end{tabular}\\[2pt]{\scriptsize Entries for the rejection ratios: median/maximum over cells.}\end{table}""")
# ---------------- S6
out.append(r"""\section{Family-level error control (full results)}
\label{sec:s6}
Direct multi-site simulation, 20{,}000 replicates per cell, with all procedures applied to shared draws. All three cell sets in this section are \emph{on-grid}: their incumbent AUROC and dependence coincide with calibration-grid nodes ($A_0=0.75$, $\rho=0.6$ for the original grid; $A_0\in\{0.65,0.85\}$, $\rho\in\{0.3,0.8\}$ for the extension, where $\rho=0.3$ lies between nodes; $A_0=0.85$, $\rho=0.9$ for the stress families). Off-grid family-level results are in Section~\ref{sec:s14}. Table~\ref{tab:s6a} gives the maximum FWER per cell set and procedure, and Table~\ref{tab:s6b} gives every stress family.
\begin{table}[htbp]\centering\scriptsize
\caption{Maximum FWER (number of cells above 0.05; number with 95\% Wilson lower bound above 0.05) per cell set (on-grid).}\label{tab:s6a}
\begin{tabular}{@{}lcccc@{}}\toprule
Procedure & Original grid (60) & Eligible extension (48) & Stress (36) & Mean power, original grid\\\midrule""")
names = [("P1_local", "Local NI 0.05"), ("P1c_local_cal", "Local NI, calibrated"), ("P2_bonf", "Bonferroni 0.05"), ("P2c_bonf_cal", "Bonferroni, calibrated"),
         ("P3_holm", "Holm 0.05"), ("P4_holm_025", "Original (Holm 0.025)"), ("P5_cal_holm", "Calibrated Holm"), ("P5s_bb_holm", "Strict calibrated"),
         ("P5p_plugin_hat", "Plug-in without MC bound"), ("P5t_t_ref", "Student-$t$ reference"), ("P5e_envelope", "Maximum over calibrated range")]
for p, lab in names:
    cells = []
    for blk in ("a_original_grid", "b_fresh_eligible", "c_mechanism_stress"):
        g = E3[(E3.block == blk) & (E3.policy == p)]
        cells.append(f"{g.fwer.max():.3f} ({int((g.fwer > 0.05).sum())}; {int((g.fwer_lo > 0.05).sum())})")
    pw = E3[(E3.block == "a_original_grid") & (E3.policy == p)].power.dropna().mean()
    out.append(f"{lab} & " + " & ".join(cells) + f" & {pw:.3f}\\\\")
out.append(r"\bottomrule\end{tabular}\end{table}")
c = E3[E3.block == "c_mechanism_stress"]
piv = c[c.policy.isin(["P3_holm", "P4_holm_025", "P5_cal_holm", "P5s_bb_holm"])].pivot_table(index=["mech", "design", "K"], columns="policy", values="fwer")
out.append(r"""\begin{table}[htbp]\centering\scriptsize
\caption{Stress families (incumbent AUROC 0.85 and dependence 0.9, both grid nodes; all sites at the margin): FWER. The empirical plasmode rows resample real paired scores and do not use these two values.}\label{tab:s6b}
\begin{tabular}{@{}llrcccc@{}}\toprule
Mechanism & Design & $K$ & Holm 0.05 & Original & Calibrated & Strict\\\midrule""")
for (m, dsg, K), r in piv.iterrows():
    out.append(f"{LAB.get(m, m)} & ${dsg.replace('x', '{\\times}')}$ & {K} & {r['P3_holm']:.3f} & {r['P4_holm_025']:.3f} & {r['P5_cal_holm']:.3f} & {r['P5s_bb_holm']:.4f}\\\\")
out.append(r"\bottomrule\end{tabular}\end{table}")
# ---------------- S7
core = E4[E4.family.isin(["original", "new"])]
pols = [("P0b_allsites_own", "All"), ("PG_pooled", "Pool"), ("P1_local", "Loc"), ("P2_bonf", "Bonf"), ("P2c_bonf_cal", "Bonf-c"), ("P3_holm", "Holm"),
        ("P4_holm_025", "Orig"), ("P5_cal_holm", "Cal"), ("P5s_bb_holm", "Strict"), ("P6_cal_holm_abs", "Joint")]


def scen_table(metric, caption, label, fmt="{:.3f}"):
    lines = [r"\begin{table}[htbp]\centering\scriptsize\setlength{\tabcolsep}{2.3pt}", rf"\caption{{{caption}}}\label{{{label}}}",
             r"\begin{tabular}{@{}lr" + "c" * len(pols) + r"@{}}\toprule", "Scenario & $K$ & " + " & ".join(l for _, l in pols) + r"\\\midrule"]
    for sc in core.scenario.unique():
        g = core[core.scenario == sc].set_index("policy")
        vals = [fmt.format(g.loc[p, metric]) if p in g.index else "--" for p, _ in pols]
        lines.append(sc.replace("_", r"\_") + f" & {int(g.K.iloc[0])} & " + " & ".join(vals) + r"\\")
    lines.append(r"\bottomrule\end{tabular}\end{table}")
    return "\n".join(lines)


out.append(r"""\section{Decision-quality benchmark (full results)}
\label{sec:s7}
There are 24 main scenarios (8 original and 16 new), with 10{,}000 replicates each and all policies on shared draws. Except for the PI-CAI-like site with incumbent AUROC 0.79, their true nuisance values are grid nodes (on-grid). Columns: All, all sites at 0.05; Pool, pooled gate; Loc, local NI; Bonf, Bonferroni; Bonf-c, calibrated Bonferroni; Holm, nominal Holm; Orig, original rule; Cal, calibrated Holm; Strict, strict calibrated; Joint, calibrated joint rule with the hypothetical $\tau=0.70$. Truth classes are defined in Section~4.3 of the main text. In the five original all-acceptable scenarios every true AUROC difference is exactly 0, so no release there can be AUROC-improving and additional adoptions add no AUROC gain. Table~\ref{tab:s7all} summarises all 16 policies over the 24 scenarios, with paired Monte Carlo standard errors for the difference from calibrated Holm. Fig.~\ref{fig:s1} shows six scenarios; Fig.~3 of the main text summarises the 24 scenarios.
\begin{figure}[htbp]\centering
\includegraphics[width=\textwidth]{figures/figS1_scenarios.pdf}
\caption{Expected AUROC-improving releases per federation (solid bars, upwards), erroneous releases (hatched, downwards) and releases at sites whose candidate AUROC is below the hypothetical requirement $\tau=0.70$ (diamonds) in six of the 24 main scenarios (10{,}000 replicates each, shared draws). These panels formed the left part of Fig.~3 in the first revision and were moved here so that the main figure can be read at journal size; Tables~\ref{tab:s7fwer}--\ref{tab:s7miss} give every scenario.}
\label{fig:s1}
\end{figure}""")
# summary of all policies over the 24 main scenarios
w = {}
rows = []
for p in POLNAME:
    g = core[core.policy == p]
    se = np.sqrt((g.se_beneficial.fillna(0) ** 2).sum())
    rows.append((p, int((g.FWER > 0.05).sum()), g.FWER.max(), g.E_erroneous_releases.sum(), g.E_beneficial_releases.sum(),
                 g.E_neutral_releases.sum(), g.E_missed_beneficial.sum(), g.E_inadequate_releases.sum(), g.adoption_fraction.mean(),
                 g.P5_minus_policy_beneficial.sum(), se))
out.append(r"""\begin{table}[htbp]\centering\scriptsize\setlength{\tabcolsep}{1.7pt}
\caption{All 16 policies over the 24 main scenarios: number of scenarios with FWER above 0.05, maximum FWER, and expected releases summed over scenarios (erroneous, AUROC-improving, neutral, missed AUROC-improving, inadequate at $\tau=0.70$), mean adoption, and the summed paired difference in AUROC-improving releases, calibrated Holm minus the policy (paired Monte Carlo SE; scenarios are independent).}\label{tab:s7all}
\begin{tabular}{@{}lrcccccccc@{}}\toprule
Policy & $>$0.05 & max FWER & erron. & improv. & neutral & missed & inadeq. & adoption & P5 $-$ policy (SE)\\\midrule""")
for (p, n05, mx, er, be, ne, mi, ina, ad, dif, se) in rows:
    d = "--" if p == "P5_cal_holm" else f"{dif:+.2f} ({se:.2f})"
    out.append(f"{POLNAME[p]} & {n05} & {mx:.4f} & {er:.3f} & {be:.2f} & {ne:.2f} & {mi:.2f} & {ina:.2f} & {ad:.3f} & {d}\\\\")
out.append(r"\bottomrule\end{tabular}\end{table}")
out.append(scen_table("FWER", "Family-wise error rate by scenario and policy.", "tab:s7fwer"))
out.append(scen_table("E_beneficial_releases", "Expected number of AUROC-improving releases per federation.", "tab:s7ben"))
out.append(scen_table("E_missed_beneficial", "Expected number of missed AUROC-improving updates per federation.", "tab:s7miss"))
# paired differences per scenario
cmp_ = [("P4_holm_025", "Original"), ("P2c_bonf_cal", "Bonferroni, cal."), ("P3_holm", "Holm 0.05"), ("P2_bonf", "Bonferroni"), ("P1_local", "Local NI")]
out.append(r"""\begin{table}[htbp]\centering\scriptsize\setlength{\tabcolsep}{2.6pt}\caption{Paired difference in expected AUROC-improving releases per federation, calibrated Holm minus comparator (paired Monte Carlo SE), in the scenarios that contain AUROC-improving sites.}\label{tab:s7paired}
\begin{tabular}{@{}l""" + "c" * len(cmp_) + r"@{}}\toprule Scenario & " + " & ".join(l for _, l in cmp_) + r"\\\midrule")
for sc in core.scenario.unique():
    g = core[core.scenario == sc].set_index("policy")
    if g.loc["P5_cal_holm", "n_beneficial"] == 0:
        continue
    out.append(sc.replace("_", r"\_") + " & " + " & ".join(f"{g.loc[p, 'P5_minus_policy_beneficial']:+.3f} ({g.loc[p, 'se_beneficial']:.3f})" for p, _ in cmp_) + r"\\")
out.append(r"\bottomrule\end{tabular}\end{table}")
out.append(r"""\begin{table}[htbp]\centering\scriptsize\caption{Risk-matched frontier: worst-case FWER over the 24 main scenarios and mean AUROC-improving release rate (scenarios containing AUROC-improving sites), by nominal level. The post-review frontier with calibrated comparators, 19 levels and bootstrap intervals is in Section~\ref{sec:s14}.}\label{tab:s7front}
\begin{tabular}{@{}lccccc@{}}\toprule Procedure & 0.005 & 0.01 & 0.025 & 0.05 & 0.10\\\midrule""")
for p, lab in (("P1_local", "Local NI"), ("P2_bonf", "Bonferroni"), ("P3_holm", "Holm"), ("P5_cal_holm", "Calibrated Holm")):
    g = FR[FR.policy == p].sort_values("alpha")
    out.append(lab + " & " + " & ".join(f"{r.worst_fwer:.3f} / {r.mean_beneficial_rate:.3f}" for r in g.itertuples()) + r"\\")
out.append(r"\bottomrule\end{tabular}\end{table}")
mg = E4[E4.family == "margin"]
out.append(r"""\begin{table}[htbp]\centering\scriptsize\caption{Margin family: three sites, $15{\times}45$, incumbent AUROC 0.75, dependence 0.6 (a single design at on-grid nuisance values); truth defined relative to each margin. Entries: FWER / mean adoption fraction.}\label{tab:s7margin}
\begin{tabular}{@{}lcccc@{}}\toprule Scenario & All sites (0.025) & Holm 0.05 & Original & Calibrated\\\midrule""")
for sc in mg.scenario.unique():
    g = mg[mg.scenario == sc].set_index("policy")
    out.append(sc.replace("MARGIN_", "").replace("_", r"\_") + " & " + " & ".join(f"{g.loc[p, 'FWER']:.4f} / {g.loc[p, 'adoption_fraction']:.4f}" for p in ("P0a_allsites_matched", "P3_holm", "P4_holm_025", "P5_cal_holm")) + r"\\")
out.append(r"\bottomrule\end{tabular}\end{table}")
ms = E4[E4.family == "misspecified"]
out.append(r"""\begin{table}[htbp]\centering\scriptsize\caption{Misspecified replicates of three new scenarios: FWER / expected AUROC-improving releases. These scenarios contain no true null at the margin; misspecified scenarios with boundary nulls are in Section~\ref{sec:s14}.}\label{tab:s7mis}
\begin{tabular}{@{}lcccc@{}}\toprule Scenario & Local NI & Original & Calibrated & Strict\\\midrule""")
for sc in ms.scenario.unique():
    g = ms[ms.scenario == sc].set_index("policy")
    out.append(sc.replace("_", r"\_") + " & " + " & ".join(f"{g.loc[p, 'FWER']:.3f} / {g.loc[p, 'E_beneficial_releases']:.2f}" for p in ("P1_local", "P4_holm_025", "P5_cal_holm", "P5s_bb_holm")) + r"\\")
out.append(r"\bottomrule\end{tabular}\end{table}")
r5 = RR[RR.policy == "P5_cal_holm"]
rv = r5.R_V.mean(); rvmax = r5.R_V.max()
d5 = json.load(open(P.legacy("05_POLICY_BENCHMARK", "e4_scenarios", "D5_large_heterogeneous_K15.json")))
s8 = (d5["metrics"]["P4_holm_025"]["site_release_rate"][8], d5["metrics"]["P5_cal_holm"]["site_release_rate"][8])
db, dse = d5["paired_vs_P5"]["P4_holm_025"]["d_beneficial"]
out.append(rf"""\paragraph{{Reasons for retention.}} Under calibrated Holm the reason \emph{{calibration not available}} was rare: it occurred in {100*rv:.2f}\% of site-replicates on average and in at most {100*rvmax:.1f}\% for any site, at sites whose estimated incumbent AUROC or dependence fell near the edge of the tabulated range. The per-site frequencies of all retention reasons are in \texttt{{e4\_retention\_reasons.csv}} in the code archive.

\paragraph{{Where calibrated Holm released fewer AUROC-improving updates than the original rule.}} In the 15-site federation the difference was ${db:+.3f}$ per federation (paired SE {dse:.3f}). It arose almost entirely at one small, accurate site ($15{{\times}}45$, incumbent AUROC 0.85, true difference $+0.03$), which the original rule released in {100*s8[0]:.1f}\% of replicates and calibrated Holm in {100*s8[1]:.1f}\%. At high incumbent accuracy the raw test is anti-conservative, so part of the original rule's release rate there is the same excess that produces its errors elsewhere; calibrated Holm's FWER in this scenario was also lower (0.010 against 0.015).""")
open(P.legacy("02_SUPPLEMENTARY_MATERIAL", "sections", "s5_s7_results.tex"), "w").write("\n".join(out))
print("written", len(out), "blocks; R_V mean %.4f max %.4f" % (rv, rvmax))
