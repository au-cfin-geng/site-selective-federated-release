"""Generate Table 4 (case studies) LaTeX from the E5/E6 result files and the post-review E7.8 critical margins."""
import json, os
from sitecal import paths as P  # noqa: E402
PICAI = P.have_picai("original_cohort/e6_picai_aggregate.json")   # not redistributed (docs/PICAI_INPUTS.md)
pic = json.load(open(P.legacy("07_CLINICAL_VALIDATION", "picai_aggregate", "e6_picai_aggregate.json"))) if PICAI else None
hd = json.load(open(P.legacy("07_CLINICAL_VALIDATION", "fed_heart_disease", "results", "e5_heart_main.json")))
rs = json.load(open(P.legacy("07_CLINICAL_VALIDATION", "fed_heart_disease", "results", "e5_heart_resplits.json")))
cm7 = json.load(open(P.legacy("12_E7_POST_REVIEW", "e7_8_margins", "e7_8_critical_margins.json")))["by_federation"]
TAUS = [0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90]
Z = 1.959963984540054
f3 = lambda x: f"{x:.3f}".replace("0.", ".", 1) if x is not None else "--"


def fp(x):
    if x is None: return "--"
    if x < 0.0001: return "$<$.0001"
    if x < 0.01: return f"{x:.4f}".replace("0.", ".", 1)
    return f"{x:.3f}".replace("0.", ".", 1)


def sd(x):
    v = f"{abs(x):.3f}".replace("0.", ".", 1)
    return ("$-$" if x < 0 else "+") + v


def tau_iv(pa):
    """Critical tau as an interval on the 0.05 grid: largest tau with calibrated p <= 0.025, up to the next tau."""
    ok = [t for t in TAUS if pa[str(t)] <= 0.025]
    if not ok:
        return "$<$.50"
    t = max(ok); nxt = TAUS[TAUS.index(t) + 1] if t < TAUS[-1] else None
    return f"[{f'{t:.2f}'.lstrip('0')},{f'{nxt:.2f}'.lstrip('0')})" if nxt else f"$\\ge${t:.2f}"


def crit_iv(c):
    if c["interval"] is None:
        return "$>$.10"
    lo, hi = c["interval"]
    if lo == 0.0:
        return f"$\\le${hi:.3f}".replace("0.", ".")
    return f"({lo:.3f},{hi:.3f}]".replace("0.", ".")


def dec(v): return "R" if v else "K"


def ci_row(auc_ci, d_ci):
    """Second line of a site: 95% CIs of the candidate AUROC and of the paired difference, in a smaller font."""
    return (" & & & {(" + f3(auc_ci[0]) + "--" + f3(auc_ci[1]) + ")} & {(" + sd(d_ci[0]) + ", " + sd(d_ci[1]) + ")}"
            + " & & & & & & & ")


rows = []
if PICAI:
    rows.append(r"\multicolumn{12}{@{}l}{\emph{PI-CAI reserve (post-review except the original decision)}}")
    pol = pic["policies_RUMC_PCNN"]; cm = pic["critical_margins_raw"]["P4_holm_025"]
    for i, s in enumerate(pic["sites"]):
        lo, hi = s["delta"] - Z * s["se_delta"], s["delta"] + Z * s["se_delta"]
        rows.append(" & ".join([s["site"], f"{s['n_pos']}/{s['n_neg']}", f3(s["auc_incumbent"]), f3(s["auc_candidate"]), sd(s["delta"]),
                                f"{s['rho_hat_pooled_within_class']:.2f}".replace("0.", "."), fp(s["p_raw"]), fp(s["p_cal"]),
                                "".join(dec(pol[p][i]) for p in ("P4_holm_025", "P5_cal_holm", "P5s_bb_holm", "P6_cal_holm_abs")),
                                f"{cm[s['site']]:.4f}".replace("0.", "."), crit_iv(cm7["PI-CAI"]["critical_margin"]["P5_cal_holm"][s["site"]]),
                                tau_iv(s["p_abs_cal_by_tau"])]))
        rows.append(ci_row(s["auc_candidate_ci95_logit"], (lo, hi)))
    rows.append(" & ".join(["ZGT", "0/37", "--", "--", "--", "--", "--", "--", "UUUU", "--", "--", "--"]))
else:
    P.skip_picai("the PI-CAI rows of the case table", "original_cohort/e6_picai_aggregate.json")
rows.append(r"\addlinespace" + "\n" + r"\multicolumn{12}{@{}l}{\emph{Fed-Heart-Disease (illustration; official split)}}")
hp = hd["policies"]; el = hp["_eligible_sites"]; hcm = hd["critical_margins_raw"]["holm_0.025"]
for s in hd["sites"]:
    if s["screen"] == "ELIGIBLE":
        i = el.index(s["site"])
        rows.append(" & ".join([s["site"], f"{s['n_pos']}/{s['n_neg']}", f3(s["auc_incumbent"]), f3(s["auc_candidate"]), sd(s["delta"]),
                                f"{s['rho_hat']:.2f}".replace("0.", "."), fp(s["p_raw"]), fp(s["p_cal"]),
                                "".join(dec(hp[p][i]) for p in ("P4_holm_025", "P5_cal_holm", "P5s_bb_holm", "P6_cal_holm_abs")),
                                f"{hcm[s['site']]:.4f}".replace("0.", "."), crit_iv(cm7["Fed-Heart-Disease"]["critical_margin"]["P5_cal_holm"][s["site"]]),
                                tau_iv({str(k): v for k, v in s["p_abs_cal_by_tau"].items()})]))
        rows.append(ci_row(s["auc_candidate_ci95"], s["delta_ci95"]))
    elif min(s["n_pos"], s["n_neg"]) <= 1:
        rows.append(" & ".join([s["site"], f"{s['n_pos']}/{s['n_neg']}", "n.e.", "n.e.", "n.e.", "--", "--", "--", "UUUU", "--", "--", "--"]))
    else:
        rows.append(" & ".join([s["site"].replace("Long Beach VA", "Long Beach"), f"{s['n_pos']}/{s['n_neg']}", f3(s["auc_incumbent"]), f3(s["auc_candidate"]), f"{sd(s['delta'])}",
                                "--", "--", "--", "UUUU", "--", "--", "--"]))
q = rs["delta_quantiles"]
resplit_note = "Over 200 re-drawn splits, the median $\\hat\\Delta$ (5th to 95th percentile) was " + "; ".join(
    f"{k} {sd(q[k][2])} ({sd(q[k][0])} to {sd(q[k][4])})" for k in ("Cleveland", "Hungary")) + "."
tex = r"""\begin{table}[htbp]
\caption{Clinical case studies. Inc., Cand.: incumbent and candidate AUROC; $\hat\Delta$: paired AUROC difference, candidate minus incumbent; the second line of each site gives the 95\% CIs of the candidate AUROC (logit scale) and of $\hat\Delta$ (DeLong); $\hat\rho$: within-class candidate--incumbent dependence; $p$: raw and calibrated non-inferiority p-values ($\delta=0.05$). Decisions O/C/S/J: original rule (Holm at 0.025), calibrated rule, strict variant and joint rule with the hypothetical $\tau=0.70$; R release, K keep, U untestable. $\delta^\ast$: margin at which the decision changes, for the original rule (finest grid) and, post review, the calibrated rule with margin-specific tables (interval on a 0.005 grid); under Holm's procedure a site's $\delta^\ast$ can depend on the other sites. $\tau^\ast$: interval for the largest requirement established by the calibrated one-sided test at 0.025. n.e.: not estimable (one negative case). """ + resplit_note + r"""}
\label{tab:cases}
\centering\scriptsize\setlength{\tabcolsep}{1.3pt}
\begin{tabular}{@{}lccccccccccc@{}}
\toprule
Site & $n_+/n_-$ & Inc. & Cand. & $\hat\Delta$ & $\hat\rho$ & $p^{\mathrm{raw}}$ & $p^{\mathrm{cal}}$ & O/C/S/J & $\delta^\ast_{\mathrm{orig}}$ & $\delta^\ast_{\mathrm{cal}}$ & $\tau^\ast$\\
\midrule
""" + "\n".join(r + r" \\" for r in rows) + r"""
\bottomrule
\end{tabular}
\end{table}
"""
open(P.legacy("01_REVISED_MANUSCRIPT", "sections", "table_cases.tex"), "w").write(tex)
print(tex)
