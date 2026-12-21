"""Check of reported numbers: every material number in the abstract and main text is recomputed from its
result file and compared with the value printed in the manuscript (the `printed` string of each claim).
If the environment variable MANUSCRIPT_SECTIONS names a folder with the manuscript's LaTeX section files, the printed
string is also searched for in the text; the manuscript itself is not part of this repository.
Writes results/tables/verified_reported_numbers.csv.
Usage: python3 -I check_reported_numbers.py   (exit code 1 if any claim fails)
"""
import csv
import json
import os
import re
import sys

import pandas as pd

from sitecal import paths as P  # noqa: E402
SEC = os.environ.get("MANUSCRIPT_SECTIONS")
TEXT = {f: open(os.path.join(SEC, f + ".tex")).read() for f in ("abstract", "introduction", "methods", "results", "discussion", "conclusion")} if SEC else None
ALL = " ".join(TEXT.values()) if TEXT else None
J = lambda *p: json.load(open(P.legacy(*p)))
PICAI = P.have_picai()          # PI-CAI site-level statistics are not redistributed (docs/PICAI_INPUTS.md)
rows = []


def claim(cid, printed, value, fmt, source, where=None):
    """printed: the exact string expected in the text; value: recomputed number(s); fmt: formats the value to compare."""
    shown = fmt(value)
    ok_value = shown == printed
    ok_text = (printed in (TEXT[where] if where else ALL)) if TEXT else None   # None: text not available
    rows.append({"id": cid, "printed": printed, "recomputed": shown, "source": source, "in_text": ok_text, "value_matches": ok_value,
                 "status": "PASS" if ok_value and ok_text is not False else "FAIL"})


r1 = lambda x: f"{x:.1f}"; r2 = lambda x: f"{x:.2f}"; r3 = lambda x: f"{x:.3f}"
e2 = pd.read_csv(P.legacy("06_ROBUSTNESS_VALIDATION", "e2_validity_cells.csv")); e2 = e2[~e2.infeasible]
e2 = e2.copy(); e2["npos"] = e2.design.str.split("x").str[0].astype(int)
g = e2[e2.mech == "binormal_gauss"].set_index(["npos", "a0", "rho"])
dd = e2[e2.mech != "monotone_logistic"]
S = "06_ROBUSTNESS_VALIDATION/e2_validity_cells.csv"
claim("tail-15", "4.7", g.loc[(15, 0.88, 0.92), "p_raw_infl_10"], r1, S)
claim("tail-17", "5.1", g.loc[(17, 0.88, 0.92), "p_raw_infl_10"], r1, S)
claim("tail-25", "3.8", g.loc[(25, 0.88, 0.92), "p_raw_infl_10"], r1, S)
claim("tail-50", "2.5", g.loc[(50, 0.88, 0.92), "p_raw_infl_10"], r1, S)
claim("tail-min-binormal", "1.1 to 5.1", (g.p_raw_infl_10.min(), g.p_raw_infl_10.max()), lambda v: f"{v[0]:.1f} to {v[1]:.1f}", S)
claim("tail-median-308", "1.55", dd.p_raw_infl_10.median(), r2, S)
claim("tail-n-cells", "308", len(dd), str, S)
claim("tail-max-all", "9.0", dd.p_raw_infl_10.max(), r1, S)
claim("A062-range", "1.4--1.6", (g.loc[(17, 0.62, 0.5), "p_raw_infl_10"], g.loc[(17, 0.62, 0.92), "p_raw_infl_10"]), lambda v: f"{min(v):.1f}--{max(v):.1f}", S)
claim("A088-rho05", "2.0 and 5.1", (g.loc[(17, 0.88, 0.5), "p_raw_infl_10"], g.loc[(17, 0.88, 0.92), "p_raw_infl_10"]), lambda v: f"{v[0]:.1f} and {v[1]:.1f}", S)
claim("by-level", "from 1.8 at 0.05 to 2.3 at 0.025 and 5.1 at 0.005", tuple(g.loc[(17, 0.88, 0.92), f"p_raw_infl_{j}"] for j in (1, 2, 10)),
      lambda v: f"from {v[0]:.1f} at 0.05 to {v[1]:.1f} at 0.025 and {v[2]:.1f} at 0.005", S)
cal = [f"p_cal_infl_{j}" for j in range(1, 11)]
claim("cal-binormal-any", "1.02", g[cal].max().max(), r2, S)
claim("cal-binormal-0005", "0.98", g.p_cal_infl_10.max(), r2, S)
_cm = g["p_cal_infl_10"]; _at = _cm.idxmin()  # (npos, a0, rho) of the most conservative binormal cell
claim("cal-conservative", "down to 0.21 times nominal at 0.005 with an accurate incumbent and a close update", (_cm.min(), _at),
      lambda v: f"down to {v[0]:.2f} times nominal at 0.005 with " + ("an accurate incumbent and a close update" if (v[1][1], v[1][2]) == (0.88, 0.92) else "MISMATCH"), S, "results")
mx = dd.groupby("mech")[cal].max().max(axis=1).drop("binormal_gauss")
claim("cal-11of13", "11 of the 13", (int((mx <= 1.2 + 1e-9).sum()), len(mx)), lambda v: f"{v[0]} of the {v[1]}", S)
claim("cal-uneq", "1.59", mx["uneq_var_b0.6"], r2, S)
claim("cal-cross", "2.43", mx["crossing_roc"], r2, S)
c3 = pd.read_csv(P.legacy("12_E7_POST_REVIEW", "summary", "e7_3a_corner.csv")); c3 = c3[~c3.infeasible.astype(bool)]
claim("edge-heavy-casemix", "1.9", max(c3[c3.mech == "bi_t3"].p_cal_r005.max(), c3[c3.mech == "mixture_casemix"].p_cal_r005.max()), r1, "12_E7_POST_REVIEW/summary/e7_3a_corner.csv")
bx = pd.read_csv(P.legacy("12_E7_POST_REVIEW", "summary", "e7_1_box.csv"))
claim("edge-binormal-cond", "1.27", bx[bx.a0 == 0.94].p_cal_cond_rmax.max(), r2, "12_E7_POST_REVIEW/summary/e7_1_box.csv")
claim("edge-abstention", "43\\%", bx[bx.a0 == 0.94].abstention.max(), lambda v: f"{100 * v:.0f}\\%", "12_E7_POST_REVIEW/summary/e7_1_box.csv")
if PICAI:
    dev = J("07_CLINICAL_VALIDATION", "picai_dev_aggregates.json")["sites"]
    rh = [dev[s][k] for s in dev for k in ("rho_ns_pos", "rho_ns_neg")]
    claim("dev-corr", "0.79--0.99", (min(rh), max(rh)), lambda v: f"{v[0]:.2f}--{v[1]:.2f}", "07_CLINICAL_VALIDATION/picai_dev_aggregates.json")

e3 = pd.read_csv(P.legacy("06_ROBUSTNESS_VALIDATION", "e3_family_cells.csv"))
S3 = "06_ROBUSTNESS_VALIDATION/e3_family_cells.csv"
p = e3[(e3.block == "a_original_grid") & (e3.config == "one_boundary_rest_ok") & (e3.policy == "P5_cal_holm")].copy()
p["npos"] = p.design.str.split("x").str[0].astype(int)
claim("power-15-17", "12--31\\%", (p[p.npos.isin([15, 17])].power.min(), p[p.npos.isin([15, 17])].power.max()), lambda v: f"{100 * v[0]:.0f}--{100 * v[1]:.0f}\\%", S3)
claim("power-50", "67--77\\%", (p[p.npos == 50].power.min(), p[p.npos == 50].power.max()), lambda v: f"{100 * v[0]:.0f}--{100 * v[1]:.0f}\\%", S3)
b = e3[(e3.block == "b_fresh_eligible") & (e3.design == "25x75") & (e3.K.astype(str) == "2") & (e3.policy == "P5_cal_holm") & (e3.a0.astype(float) == 0.85) & (e3.config == "several_boundary")]
claim("power-corr", "from 0.50 at correlation 0.3 to 0.90 at 0.8", (b[b.rho.astype(float) == 0.3].power.iloc[0], b[b.rho.astype(float) == 0.8].power.iloc[0]),
      lambda v: f"from {v[0]:.2f} at correlation 0.3 to {v[1]:.2f} at 0.8", S3)
s12 = J("04_STATISTICAL_METHOD", "results_s11_s12.json")
gap10 = [x for x in s12["S12"] if abs(x["true_auc"] - x["tau"] - 0.10) < 1e-9]
# abs-events: sentence moved from the main text to the Supplement in the final round (20 Nov 2026); not a main-text claim any more
# abs-events-005: sentence moved from the main text to the Supplement in the final round (20 Nov 2026); not a main-text claim any more
claim("translation-9", "about nine", [x for x in s12["S11"] if x["incumbent_auc"] == 0.8][0]["loss_points"], lambda v: "about nine" if round(v) == 9 else str(v), "04_STATISTICAL_METHOD/results_s11_s12.json")

tv = J("09_REPRODUCIBILITY", "main_table_values.json")
t2 = tv["table2"]
claim("holm-orig-grid", "24 of the 60", t2["Original grid (60)|P3_holm"][1], lambda v: f"{v} of the 60", S3)
claim("fixed-binormal", "0.108", t2["Stress, binormal model (4)|P4_holm_025"][0], r3, S3)
claim("fixed-between", "0.251", t2["Stress, binormal model (16)|P4_holm_025"][0], r3, "e7_3b_family.csv")
claim("fixed-roc", "0.494", t2["Stress, ROC-shape departures (32)|P4_holm_025"][0], r3, "e7_3b_family.csv")
claim("cal-roc", "0.074", max(t2["Stress, ROC-shape departures (8)|P5_cal_holm"][0], t2["Stress, ROC-shape departures (32)|P5_cal_holm"][0]), r3, "table 2")
claim("cal-least-fav", "0.055", t2["Least favourable settings (12)|P5_cal_holm"][0], r3, "e7_4b_family.csv")
claim("power-gain", "(0.390 against 0.349)", (t2["power_original"]["P5_cal_holm"], t2["power_original"]["P4_holm_025"]), lambda v: f"({v[0]:.3f} against {v[1]:.3f})", S3)
t3 = tv["table3"]
claim("pol-cal-max", "0.047", t3["P5_cal_holm"]["max_fwer"], r3, "05_POLICY_BENCHMARK/e4_metrics_long.csv")
claim("pol-local", "5 federations (up to 0.20)", (t3["P1_local"]["n_over"], t3["P1_local"]["max_fwer"]), lambda v: f"{v[0]} federations (up to {v[1]:.2f})", "e4")
claim("pol-holm-bonf", "3 (0.094 and 0.063)", (t3["P3_holm"]["n_over"], t3["P3_holm"]["max_fwer"], t3["P2_bonf"]["max_fwer"]), lambda v: f"{v[0]} ({v[1]:.3f} and {v[2]:.3f})", "e4")
claim("pol-fixed", "1 (0.062)", (t3["P4_holm_025"]["n_over"], t3["P4_holm_025"]["max_fwer"]), lambda v: f"{v[0]} ({v[1]:.3f})", "e4")
claim("pol-pooled", "11 (1.00)", (t3["PG_pooled"]["n_over"], t3["PG_pooled"]["max_fwer"]), lambda v: f"{v[0]} ({v[1]:.2f})", "e4")
claim("pol-allsites", "0.5 of 43", (t3["P0a_allsites_matched"]["improving"], t3["n_improvable_sites"]), lambda v: f"{v[0]:.1f} of {v[1]:.0f}", "e4")
claim("pol-cal-rel", "19.6 released, 23.4 missed", (t3["P5_cal_holm"]["improving"], t3["P5_cal_holm"]["missed"]), lambda v: f"{v[0]:.1f} released, {v[1]:.1f} missed", "e4")
claim("pol-joint", "3.47 to 0.01", (t3["P5_cal_holm"]["inadequate"], t3["P6_cal_holm_abs"]["inadequate"]), lambda v: f"{v[0]:.2f} to {v[1]:.2f}", "e4")
claim("pol-joint-imp", "(10.0)", t3["P6_cal_holm_abs"]["improving"], lambda v: f"({v:.1f})", "e4")
e4 = pd.read_csv(P.legacy("05_POLICY_BENCHMARK", "e4_metrics_long.csv"))
d5 = e4[(e4.scenario == "D5_large_heterogeneous_K15") & (e4.policy == "PG_pooled")].iloc[0]
claim("pooled-D5", "all five harmed sites", (d5.E_erroneous_releases, d5.n_unacceptable), lambda v: "all five harmed sites" if v[0] == v[1] == 5 else str(v), "e4")
fb = J("12_E7_POST_REVIEW", "e7_6_replay_e4", "frontier_bootstrap.json")
claim("front-B", "(0.463)", fb["point"]["t0.05"]["benefit"]["P5_cal_holm"], lambda v: f"({v:.3f})", "frontier_bootstrap.json")
claim("front-bonfc", "by only 0.027 (95\\% interval 0.026--0.028)", (fb["point"]["t0.05"]["P5_minus"]["P2c_bonf_cal"], *fb["ci"]["t0.05"]["P2c_bonf_cal"][:2]),
      lambda v: f"by only {v[0]:.3f} (95\\% interval {v[1]:.3f}--{v[2]:.3f})", "frontier_bootstrap.json")
claim("front-localc", "($-0.012$; $-0.023$ to $0.001$)", (fb["point"]["t0.05"]["P5_minus"]["P1c_local_cal"], *fb["ci"]["t0.05"]["P1c_local_cal"][:2]),
      lambda v: f"(${v[0]:.3f}$; ${v[1]:.3f}$ to ${v[2]:.3f}$)", "frontier_bootstrap.json")
m5 = pd.read_csv(P.legacy("12_E7_POST_REVIEW", "summary", "e7_5_scenarios.csv"))
pc = m5[m5.policy == "P5_cal_holm"] if "policy" in m5 else None
if pc is not None and "FWER" in m5:
    claim("mis-3of15", "3 of 15 misspecified variants", (int((pc.FWER > 0.05).sum()), len(pc)), lambda v: f"{v[0]} of {v[1]} misspecified variants", "e7_5_scenarios.csv")
    claim("mis-max", "(up to 0.061)", pc.FWER.max(), lambda v: f"(up to {v:.3f})", "e7_5_scenarios.csv")

if PICAI:
    e6 = {s["site"]: s for s in J("07_CLINICAL_VALIDATION", "picai_aggregate", "e6_picai_aggregate.json")["sites"]}
    fr = J("07_CLINICAL_VALIDATION", "picai_full_reserve", "aggregate", "full_reserve_aggregate.json")
    FS = "picai_full_reserve/aggregate/full_reserve_aggregate.json"
    R = fr["sites"]["RUMC"]; Z = fr["sites"]["ZGT"]
    claim("orig-p-rumc", "$p=0.018$", e6["RUMC"]["p_raw"], lambda v: f"$p={v:.3f}$", "e6_picai_aggregate.json")
    claim("orig-p-pcnn", "$p=0.0006$", e6["PCNN"]["p_raw"], lambda v: f"$p={v:.4f}$", "e6_picai_aggregate.json")
    claim("rumc-auc", "candidate 0.73 against 0.81; incumbent 0.70 against 0.79", (R["auc_candidate"], e6["RUMC"]["auc_candidate"], R["auc_incumbent"], e6["RUMC"]["auc_incumbent"]),
          lambda v: f"candidate {v[0]:.2f} against {v[1]:.2f}; incumbent {v[2]:.2f} against {v[3]:.2f}", FS)
    sel = fr["selection_impact"]["RUMC"]
    claim("rumc-added", "0.64 and 0.60, against 0.81 and 0.79", (sel["positives_with_AI_delineation_only"]["auc_candidate_vs_all_site_negatives"], sel["positives_with_AI_delineation_only"]["auc_incumbent_vs_all_site_negatives"],
          sel["positives_with_human_delineation"]["auc_candidate_vs_all_site_negatives"], sel["positives_with_human_delineation"]["auc_incumbent_vs_all_site_negatives"]),
          lambda v: f"{v[0]:.2f} and {v[1]:.2f}, against {v[2]:.2f} and {v[3]:.2f}", FS)
    claim("rumc-delta", "($+0.024$, 95\\% CI $-0.029$ to $+0.078$)", (R["delta"], *R["delta_ci95_wald"]), lambda v: f"(${v[0]:+.3f}$, 95\\% CI ${v[1]:+.3f}$ to ${v[2]:+.3f}$)", FS)
    claim("rumc-pcal", "calibrated $p=0.0046$ against 0.029", (R["p_cal"], e6["RUMC"]["p_cal"]), lambda v: f"calibrated $p={v[0]:.4f}$ against {v[1]:.3f}", FS)
    k6 = J("16_CLINICAL_AI_SPRINT", "k6_critical_margins", "k6_critical_margins.json")
    claim("rumc-crit", "0.022 rather than 0.041", (k6["complete_203"]["critical_margin"]["P5_cal_holm"]["RUMC"]["critical"], k6["original_140"]["critical_margin"]["P5_cal_holm"]["RUMC"]["critical"]),
          lambda v: f"{v[0]:.3f} rather than {v[1]:.3f}", "16_CLINICAL_AI_SPRINT/k6_critical_margins/k6_critical_margins.json", "results")
    claim("rho-sites", "0.84 at RUMC, 0.90 at PCNN", (R["rho_hat_pooled_within_class"], fr["sites"]["PCNN"]["rho_hat_pooled_within_class"]),
          lambda v: f"{v[0]:.2f} at RUMC, {v[1]:.2f} at PCNN", "picai_full_reserve/aggregate/full_reserve_aggregate.json", "results")
    isup = fr["selection_impact"]["ISUP_ge3_share_all_sites"]
# site evidence profiles (Results 3.6, Methods, Discussion): 19 Nov grid + 20 Nov extension, checks and sensitivity
import numpy as _np
sp = J("16_CLINICAL_AI_SPRINT", "research", "site_evidence_profiles", "site_evidence_profiles.json")
fx = J("17_FINAL_RESEARCH_POLISH", "results", "fig3_checks_and_sensitivity.json")
_c = lambda prof, n: next(c for c in sp["cells"][prof] + fx["C3_extended_cells"][prof] if c["n_pos"] == n)
SPS = "16_CLINICAL_AI_SPRINT/.../site_evidence_profiles.json + 17_FINAL_RESEARCH_POLISH/results/fig3_checks_and_sensitivity.json"
_r15 = lambda prof: _c(prof, 15)["ratio_uncalibrated"]["0.005"]
claim("prof-15", "1.3 times as often as nominal under RUMC's and PCNN's conditions, 2.9 times under ZGT's and 5.3 times for an accurate model with a close update",
      (_r15("RUMC"), _r15("PCNN"), _r15("ZGT"), _r15("Mature model, incremental update")),
      lambda v: (f"{v[0]:.1f} times as often as nominal under RUMC's and PCNN's conditions" if f"{v[0]:.1f}" == f"{v[1]:.1f}" else "MISMATCH")
                + f", {v[2]:.1f} times under ZGT's and {v[3]:.1f} times for an accurate model with a close update", SPS, "results")
_ev = fx["events_needed_80pct_base_profiles_15_to_240"]
_e = lambda prof: _ev[prof]["equal (0) | alpha 0.05/3"]
claim("prof-events", "about 36 events were needed for the accurate model with a close update, 50 under ZGT's conditions, 98 under PCNN's, 124 under RUMC's and 144 with a less similar update",
      (_e("Mature model, incremental update"), _e("ZGT"), _e("PCNN"), _e("RUMC"), _e("Mature model, less correlated update")),
      lambda v: f"about {v[0]:.0f} events were needed for the accurate model with a close update, {v[1]:.0f} under ZGT's conditions, {v[2]:.0f} under PCNN's, {v[3]:.0f} under RUMC's and {v[4]:.0f} with a less similar update", SPS, "results")
claim("prof-better", "31 or fewer for an update 0.05 better", max(_ev[k]["better (+0.05) | alpha 0.05/3"] for k in _ev),
      lambda v: f"{v:.0f} or fewer for an update 0.05 better", SPS, "results")
_sr = {c: fx["C2_parameter_sensitivity"][c]["events_needed_range"]["0.05/3"] for c in ("RUMC", "PCNN", "ZGT")}
claim("prof-sens", "the events needed ranged from 69 to 207 at RUMC, 53 to 173 at PCNN and 22 to 125 at ZGT", _sr,
      lambda v: f"the events needed ranged from {v['RUMC']['min']:.0f} to {v['RUMC']['max']:.0f} at RUMC, {v['PCNN']['min']:.0f} to {v['PCNN']['max']:.0f} at PCNN and {v['ZGT']['min']:.0f} to {v['ZGT']['max']:.0f} at ZGT", SPS, "results")
claim("prof-sens-zgt", "from 1.4 to 10 times nominal", fx["C2_parameter_sensitivity"]["ZGT"]["ratio_at_15_range"],
      lambda v: f"from {v[0]:.1f} to {v[1]:.0f} times nominal", SPS, "results")
_fold = [ _sr[c]["max"] / _sr[c]["min"] for c in _sr]
_W = {2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven"}
claim("prof-sens-fold", "varied three- to six-fold", _fold, lambda v: f"varied {_W[round(min(v))]}- to {_W[round(max(v))]}-fold", SPS, "discussion")
_ck = fx["C1_full_procedure_checks"]
_d = lambda full, orc: max(abs(full[d][a] - orc[d][a]) for d in ("equal (0)", "better (+0.05)") for a in ("0.05/3", "0.05"))
_dr = _d(_ck["RUMC 32/76 (19 Nov)"]["plugin_procedure"], _ck["RUMC 32/76 (19 Nov)"]["oracle"])
_dz = _d(_ck["F2 ZGT 50/168"]["full_procedure"], _ck["F2 ZGT 50/168"]["oracle"])
_dm = _d(_ck["F1 accurate model, close update 17/76"]["full_procedure"], _ck["F1 accurate model, close update 17/76"]["oracle"])
_lower = all(_ck["F1 accurate model, close update 17/76"]["full_procedure"][d][a] <= _ck["F1 accurate model, close update 17/76"]["oracle"][d][a] for d in ("equal (0)", "better (+0.05)") for a in ("0.05/3", "0.05"))
claim("prof-check", "within 0.02 of the planning curves at RUMC's design and at 50 events under ZGT's conditions, but up to 0.06 less often at 17 events", (_dr, _dz, _dm, _lower),
      lambda v: ("within 0.02 of the planning curves at RUMC's design and at 50 events under ZGT's conditions" if max(v[0], v[1]) <= 0.02 else "MISMATCH")
                + (f", but up to {v[2]:.2f} less often at 17 events" if v[3] else ", MISMATCH"), SPS, "results")
claim("prof-check-disc", "optimistic by up to 0.06 at the smallest design checked", _dm, lambda v: f"optimistic by up to {v:.2f} at the smallest design checked", SPS, "discussion")
_pc = sp["plugin_check_RUMC_32x76"]["plugin_procedure"]["equal (0)"]
claim("prof-rumc-now", "probability 0.24 at 0.05/3 and 0.42 at 0.05", (_pc["0.05/3"], _pc["0.05"]),
      lambda v: f"probability {v[0]:.2f} at 0.05/3 and {v[1]:.2f} at 0.05", SPS, "results")
claim("liu-005", "1.8 against up to 1.9 times nominal", (g.loc[(17, 0.88, 0.92), "p_raw_infl_1"], 0.0930 / 0.05),
      lambda v: f"{v[0]:.1f} against up to {v[1]:.1f} times nominal", S + " + Liu et al. 2006 Table I (0.0930 at nominal 0.05; 17_FINAL_RESEARCH_POLISH/literature)", "discussion")
claim("intro-005", "1.8 times as often as nominal at 0.05", g.loc[(17, 0.88, 0.92), "p_raw_infl_1"], lambda v: f"{v:.1f} times as often as nominal at 0.05", S, "introduction")
# tail-error decomposition (Discussion 4.2; exploratory, final writing round, protocol 18_FINAL_WRITING_POLISH/protocols/PROTOCOL_TAIL_MECHANISM.md)
tm = {r["name"][:2]: r for r in J("18_FINAL_WRITING_POLISH", "results", "tail_mechanism.json")["profiles"]}
STM = "18_FINAL_WRITING_POLISH/results/tail_mechanism.json"
claim("mech-oracle", "0.46 times as often as nominal at 0.005 instead of about five times", (tm["P1"]["ratio"]["oracle_sd 0.005"], tm["P1"]["ratio"]["standard 0.005"]),
      lambda v: f"{v[0]:.2f} times as often as nominal at 0.005 instead of " + ("about five times" if 4.5 <= v[1] < 5.5 else "MISMATCH"), STM, "discussion")
claim("mech-spearman", "rank correlation $-0.58$, against $-0.23$ at correlation 0.5", (tm["P1"]["spearman_delta_se"], tm["P2"]["spearman_delta_se"], tm["P2"]["rho"]),
      lambda v: f"rank correlation ${v[0]:.2f}$, against ${v[1]:.2f}$ at correlation {v[2]:.1f}", STM, "discussion")
claim("mech-profile", "17 events, incumbent AUROC 0.88 and correlation 0.92", (tm["P1"]["n_pos"], tm["P1"]["a0"], tm["P1"]["rho"]),
      lambda v: f"{v[0]} events, incumbent AUROC {v[1]:.2f} and correlation {v[2]:.2f}", STM, "discussion")
if PICAI:
    dg = J("07_CLINICAL_VALIDATION", "picai_full_reserve", "aggregate", "delineation_groups_aggregate.json")
    _c = dg["prespecified"]["clinical"]; _e = dg["prespecified"]["expert_masks"]; _p = dg["posthoc_after_first_run"]
    _g3 = lambda k: sum(v for g_, v in _c[k]["case_ISUP"].items() if int(g_) >= 3)
    claim("isup", "9 of 15, against 7 of 17", (_g3("reserve|RUMC|without_expert"), _c["reserve|RUMC|without_expert"]["n"], _g3("reserve|RUMC|with_expert"), _c["reserve|RUMC|with_expert"]["n"]),
          lambda v: f"{v[0]} of {v[1]}, against {v[2]} of {v[3]}", "picai_full_reserve/aggregate/delineation_groups_aggregate.json", "results")
    claim("delin-years", "2011--2013, and the added cancers came from 2014--2020", (_p["all_splits|RUMC|with_expert"]["mri_year_min_max"], _p["reserve|RUMC|without_expert"]["mri_year_min_max"]),
          lambda v: f"{int(v[0][0])}--{int(v[0][1])}, and the added cancers came from {int(v[1][0])}--{int(v[1][1])}", "picai_full_reserve/aggregate/delineation_groups_aggregate.json", "results")
    claim("delin-volume", "median 0.6 against 1.9 ml", (_e["reserve|RUMC|without_expert|Pooch25"]["lesion_ml_nonempty"]["median"], _e["reserve|RUMC|with_expert|original"]["lesion_ml_nonempty"]["median"]),
          lambda v: f"median {v[0]:.1f} against {v[1]:.1f} ml", "picai_full_reserve/aggregate/delineation_groups_aggregate.json", "results")
    # delin-empty: sentence moved from the main text to Supplement S10 in the final independent review (22 Nov 2026); not a main-text claim any more
    claim("train-noexpert", "150 of the 304 training cancers", (dg["prespecified"]["training_eligible_positives_without_expert"], dg["prespecified"]["training_eligible_positives_total"]),
          lambda v: f"{v[0]} of the {v[1]} training cancers", "picai_full_reserve/aggregate/delineation_groups_aggregate.json", "methods")
    claim("zgt", "(AUROC 0.86 against 0.83; difference $+0.032$, $-0.056$ to $+0.120$)", (Z["auc_candidate"], Z["auc_incumbent"], Z["delta"], *Z["delta_ci95_wald"]),
          lambda v: f"(AUROC {v[0]:.2f} against {v[1]:.2f}; difference ${v[2]:+.3f}$, ${v[3]:+.3f}$ to ${v[4]:+.3f}$)", FS)
    claim("taustar", "At RUMC the candidate's estimated AUROC was 0.73, but the largest requirement that the calibrated test could show was 0.60; at PCNN it was below 0.50",
          (R["auc_candidate"], R["critical_tau_0025"], fr["sites"]["PCNN"]["critical_tau_0025"]),
          lambda v: (f"At RUMC the candidate's estimated AUROC was {v[0]:.2f}, but the largest requirement that the calibrated test could show was {v[1]:.2f}; at PCNN it was below 0.50"
                     if v[2] is None else str(v)), FS, "results")
    claim("taustar-disc", "RUMC's candidate had an estimated AUROC of 0.73, above the illustrative 0.70, but could be shown to exceed only 0.60", (R["auc_candidate"], R["critical_tau_0025"]),
          lambda v: f"RUMC's candidate had an estimated AUROC of {v[0]:.2f}, above the illustrative 0.70, but could be shown to exceed only {v[1]:.2f}" if v[0] > 0.70 else "MISMATCH", FS, "discussion")
    op = R["operating_point"]
    claim("oppoint", "2 more of the 32 cancers at RUMC than the incumbent and referred 4 more of the 76", (op["sensitivity_difference"]["difference"] * 32, -op["specificity_difference"]["difference"] * 76),
          lambda v: f"{round(v[0])} more of the 32 cancers at RUMC than the incumbent and referred {round(v[1])} more of the 76", FS)
    claim("disc-se", "(0.027) was about half that of either AUROC (0.051 and 0.055)", (R["se_delta"], R["auc_candidate_se_delong"], R["auc_incumbent_se_delong"]),
          lambda v: f"({v[0]:.3f}) was about half that of either AUROC ({v[1]:.3f} and {v[2]:.3f})", FS)
    claim("disc-r", "correlation of 0.87", R["corr_auc_estimates"], lambda v: f"correlation of {v:.2f}", FS)
    claim("disc-shift", "0.08--0.09", (e6["RUMC"]["auc_candidate"] - R["auc_candidate"], e6["RUMC"]["auc_incumbent"] - R["auc_incumbent"]),
          lambda v: f"{min(v):.2f}--{max(v):.2f}", FS)
    claim("pcnn-auc", "(0.62; 95\\% CI 0.45--0.77)", (e6["PCNN"]["auc_candidate"], *e6["PCNN"]["auc_candidate_ci95_logit"]), lambda v: f"({v[0]:.2f}; 95\\% CI {v[1]:.2f}--{v[2]:.2f})", "e6")
    claim("pcnn-inc", "incumbent with AUROC 0.55", e6["PCNN"]["auc_incumbent"], lambda v: f"incumbent with AUROC {v:.2f}", "e6")
h = J("07_CLINICAL_VALIDATION", "fed_heart_disease", "results", "e5_heart_resplits.json")
txt = json.dumps(h)
# heart-resplit: sentence moved from the main text to the Supplement in the final round (20 Nov 2026); not a main-text claim any more

# Monte Carlo standard error of the headline ratios (binomial, 60,000 replicates, level 0.005)
_mc = max((g.loc[(n, 0.88, 0.92), "p_raw_infl_10"] * 0.005 * (1 - g.loc[(n, 0.88, 0.92), "p_raw_infl_10"] * 0.005) / 60000) ** 0.5 / 0.005 for n in (15, 17, 25, 50))
claim("tail-mcse", "Monte Carlo standard error up to 0.13", _mc, lambda v: f"Monte Carlo standard error up to {v:.2f}", S, "results")
# exploratory ROC-slope series (Results 3.3, Discussion 4.5; Protocol 7, 19_FINAL_INDEPENDENT_REVIEW/protocols/PROTOCOL_SLOPE_SERIES.md)
SSL = "19_FINAL_INDEPENDENT_REVIEW/results/slope_series.json"
sl = {(m["b_c"], m["b_0"]): m for m in J("19_FINAL_INDEPENDENT_REVIEW", "results", "slope_series.json")["mechanisms"]}
_cm = lambda b: sl[(b, b)]["cal_max_any_level"]
claim("slope-common", "With a common slope, the test stayed within 1.2 times nominal down to 0.8 (largest ratio 1.12; implied ten-site FWER up to 0.054) and exceeded it at 0.7 (1.36)",
      (tuple(_cm(b) for b in (1.5, 1.0, 0.9, 0.8)), max(sl[(b, b)]["fwer10_cal_max"] for b in (0.9, 0.8)), _cm(0.7), _cm(0.6)),
      lambda v: (f"With a common slope, the test stayed within 1.2 times nominal down to 0.8 (largest ratio {max(v[0]):.2f}; implied ten-site FWER up to {v[1]:.3f}) and exceeded it at 0.7 ({v[2]:.2f})"
                 if max(v[0]) <= 1.2 < min(v[2], v[3]) and abs(max(v[0]) - v[0][3]) < 1e-12 else "MISMATCH"), SSL, "results")
claim("slope-cand-lower", "already at 0.85 against 1.15 (1.46)", (sl[(0.85, 1.15)]["cal_max_any_level"], sl[(0.85, 1.15)]["cells_failing_V"]),
      lambda v: f"already at 0.85 against 1.15 ({v[0]:.2f})" if v[1] >= 1 else "MISMATCH", SSL, "results")
claim("slope-conservative", "made the test conservative (at most 0.94)", max(sl[k]["cal_max_any_level"] for k in ((1.15, 0.85), (1.3, 0.7), (1.5, 1.5))),
      lambda v: f"made the test conservative (at most {v:.2f})", SSL, "results")
claim("slope-disc", "stayed within 1.2 times nominal for binormal slopes of 0.8 or more, but not at 0.7 or less, nor when the update's slope was below the current model's",
      (tuple(_cm(b) for b in (1.5, 1.0, 0.9, 0.8)), tuple(_cm(b) for b in (0.7, 0.6)), (sl[(0.85, 1.15)]["cal_max_any_level"], sl[(0.7, 1.3)]["cal_max_any_level"])),
      lambda v: ("stayed within 1.2 times nominal for binormal slopes of 0.8 or more, but not at 0.7 or less, nor when the update's slope was below the current model's"
                 if max(v[0]) <= 1.2 and min(v[1]) > 1.2 and min(v[2]) > 1.2 else "MISMATCH"), SSL, "discussion")
_ab = pd.read_csv(P.legacy("12_E7_POST_REVIEW", "summary", "e7_2a_abs.csv")); _ab = _ab[~_ab.infeasible.astype(bool)]
_abf = lambda m: int((~_ab[_ab.mech == m].p_abs_cal_V.astype(bool)).sum())   # cells failing criterion V (candidate slope: 0.6 in uneq_var_b0.6, 0.7 in crossing_roc)
claim("slope-abs", "valid within the binormal model, but not with a candidate slope of 0.6 or 0.7", (_abf("binormal_gauss"), _abf("uneq_var_b0.6"), _abf("crossing_roc")),
      lambda v: "valid within the binormal model, but not with a candidate slope of 0.6 or 0.7" if v[0] == 0 and v[1] > 0 and v[2] > 0 else f"MISMATCH {v}",
      "12_E7_POST_REVIEW/summary/e7_2a_abs.csv", "results")

claim("prof-15-design", "(with 67 patients without the outcome; 4.7 with 32 in Section", (next(c for c in sp["cells"]["Mature model, incremental update"] if c["n_pos"] == 15)["n_neg"], g.loc[(15, 0.88, 0.92), "p_raw_infl_10"]),
      lambda v: f"(with {v[0]} patients without the outcome; {v[1]:.1f} with 32 in Section", SPS, "results")
if PICAI:
    claim("disc-score-corr", "(a different quantity from the score correlation of 0.84)", R["rho_hat_pooled_within_class"],
          lambda v: f"(a different quantity from the score correlation of {v:.2f})", FS, "discussion")
claim("valid-tolerance", "below about 0.06", 1 - (1 - 1.2 * 0.05 / 10) ** 10, lambda v: "below about 0.06" if 0.055 < v <= 0.06 else f"MISMATCH {v}", "Proposition 1: 1 - (1 - 1.2 x 0.05/m)^m <= 0.06", "methods")

out = P.legacy("09_REPRODUCIBILITY", "verified_reported_numbers.csv")
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
fails = [r for r in rows if r["status"] != "PASS"]
print(f"{len(rows)} claims checked; {len(rows) - len(fails)} pass; {len(fails)} fail")
if not PICAI:
    P.skip_picai("the claims about the PI-CAI case study")
for r in fails:
    print("FAIL", r)
sys.exit(1 if fails else 0)
