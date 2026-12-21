"""analyze_full_reserve.py -- aggregate-only analysis of the complete 203-case PI-CAI reserve (Protocol 3, sections 6-7;
post hoc).

Inputs (restricted; not distributed with this code; formats in docs/PICAI_INPUTS.md):
  --original-joined  joined predictions of the two research models for the 140 cases of the original cohort (the E6 input)
  --complete-joined  joined predictions for all 203 reserve cases
  --cases            case metadata of the 203 reserve cases (patient, MRI date, expert delineation, grade group)
It also reads the outputs of run_e6_picai.py, run_e7_picai_operating_points.py and picai_development_aggregates.py
(data/picai_aggregates/) and the calibration tables (results/calibration_tables/: E1 tables 15x32 and 17x76, and the
full-reserve tables 32x76 from `make picai-tables`).
Outputs, in data/picai_aggregates/complete_reserve/ (no case identifier, no case-level value, no cross-tabulation of cases):
full_reserve_aggregate.json and reproduction_checks.json.
Per-site statistics reuse run_e6_picai.py and run_e7_picai_operating_points.py line for line; check R4 verifies that
this script reproduces their stored outputs from the 140 original-cohort predictions before its full-reserve output is
written. Check R3 of the original run (re-executing the earlier analysis code of the separate model-training project
on its stored predictions) is not part of this version, because that code is not distributed.
Usage: python3 -I experiments/picai/analyze_full_reserve.py --original-joined A.csv --complete-joined B.csv --cases C.csv
"""
import argparse
import hashlib
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

from sitecal import calib, core, policies  # noqa: E402
from sitecal import paths as P  # noqa: E402

OUT = P.legacy("07_CLINICAL_VALIDATION", "picai_full_reserve", "aggregate")          # data/picai_aggregates/complete_reserve
REF_E6 = P.legacy("07_CLINICAL_VALIDATION", "picai_aggregate", "e6_picai_aggregate.json")
REF_E7 = P.legacy("12_E7_POST_REVIEW", "e7_10_picai_oppoints", "e7_10_picai_operating_points.json")
STORE = calib.TableStore(P.legacy("04_STATISTICAL_METHOD", "tables"))
MARGIN, ALPHA, ALPHA_EFF, TAU = 0.05, 0.05, 0.025, 0.70
TAU_GRID = [0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90]
Z = 1.959963984540054
DEV = json.load(open(P.legacy("07_CLINICAL_VALIDATION", "picai_dev_aggregates.json")))
THR = DEV["threshold_90pct_dev_sensitivity"]
SITES = ["RUMC", "PCNN", "ZGT"]


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# ----------------------------------------------------------------- interval helpers (verbatim from E6 / E7.10)
def cp(k, n, conf=0.95):
    a = (1 - conf) / 2
    lo = 0.0 if k == 0 else stats.beta.ppf(a, k, n - k + 1)
    hi = 1.0 if k == n else stats.beta.ppf(1 - a, k + 1, n - k)
    return [float(lo), float(hi)]


def wilson(k, n):
    p = k / n
    den = 1 + Z * Z / n
    c = (p + Z * Z / (2 * n)) / den
    h = Z * np.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n)) / den
    return c - h, c + h


def newcombe_paired(x1, x2):
    x1, x2 = np.asarray(x1, bool), np.asarray(x2, bool)
    n = len(x1)
    a = int((x1 & x2).sum()); b = int((x1 & ~x2).sum()); c = int((~x1 & x2).sum()); d = int((~x1 & ~x2).sum())
    p1, p2 = (a + b) / n, (a + c) / n
    l1, u1 = wilson(a + b, n); l2, u2 = wilson(a + c, n)
    den = np.sqrt(float((a + b) * (c + d) * (a + c) * (b + d)))
    num = a * d - b * c
    if num > 0:
        num = max(num - n / 2, 0.0)
    phi = num / den if den > 0 else 0.0
    dl = np.sqrt(max((p1 - l1) ** 2 - 2 * phi * (p1 - l1) * (u2 - p2) + (u2 - p2) ** 2, 0.0))
    de = np.sqrt(max((u1 - p1) ** 2 - 2 * phi * (u1 - p1) * (p2 - l2) + (p2 - l2) ** 2, 0.0))
    D = p1 - p2
    return {"difference": float(D), "ci95": [float(D - dl), float(D + de)]}


def holm_adjusted(p):
    """Holm-adjusted p-values (step-down, monotone)."""
    p = np.asarray(p, float); m = len(p)
    order = np.argsort(p); adj = np.empty(m); run = 0.0
    for r, i in enumerate(order):
        run = max(run, min(1.0, (m - r) * p[i])); adj[i] = run
    return adj


def nsr(a, b):
    sa, sb = core.normal_scores(a[None]), core.normal_scores(b[None])
    return float(np.corrcoef(sa[0], sb[0])[0, 1])


# ----------------------------------------------------------------- per-site statistics (E6 logic)
def site_block(s):
    y = s.y_true.to_numpy().astype(int).astype(bool)
    sc, s0 = s.candidate_y_score.to_numpy(float), s.incumbent_y_score.to_numpy(float)
    n_pos, n_neg = int(y.sum()), int((~y).sum())
    screen = policies.screen(n_pos, n_neg)
    rec = {"site": None, "n_pos": n_pos, "n_neg": n_neg, "screen": screen}
    if screen == "R_N":
        return rec, None, None
    d_ = (sc[y][None], sc[~y][None], s0[y][None], s0[~y][None])
    r = core.delong_paired(*d_)
    lo_c, hi_c = core.auc_logit_interval(r["auc_c"], r["se_c"], Z)
    lo_0, hi_0 = core.auc_logit_interval(r["auc_0"], r["se_0"], Z)
    p_raw = core.ni_pvalue(r["delta"], r["se_delta"], MARGIN)[0]
    rho, zb, sez = core.within_class_rho(*d_)
    rec.update({
        "auc_candidate": float(r["auc_c"][0]), "auc_candidate_se_delong": float(r["se_c"][0]), "auc_candidate_ci95_logit": [float(lo_c[0]), float(hi_c[0])],
        "auc_incumbent": float(r["auc_0"][0]), "auc_incumbent_se_delong": float(r["se_0"][0]), "auc_incumbent_ci95_logit": [float(lo_0[0]), float(hi_0[0])],
        "delta": float(r["delta"][0]), "se_delta": float(r["se_delta"][0]),
        "delta_ci95_wald": [float(r["delta"][0] - Z * r["se_delta"][0]), float(r["delta"][0] + Z * r["se_delta"][0])],
        "corr_auc_estimates": float(r["cov"][0] / (r["se_c"][0] * r["se_0"][0])),
        "p_raw": float(p_raw[0]), "rho_hat_pooled_within_class": float(rho[0]),
        "rho_ci95": [float(np.tanh(zb[0] - 1.96 * sez)), float(np.tanh(zb[0] + 1.96 * sez))],
        "rho_ns_positives": nsr(sc[y], s0[y]), "rho_ns_negatives": nsr(sc[~y], s0[~y]),
        "tie_fraction_candidate": float(1 - len(np.unique(sc)) / len(sc)), "tie_fraction_incumbent": float(1 - len(np.unique(s0)) / len(s0)),
    })
    if screen == "ELIGIBLE":
        st = policies.site_statistics([d_], MARGIN, STORE, taus=(TAU,))[0]
        at = STORE.abs(n_pos, n_neg)
        pa = {t: float(at.calibrated(core.abs_pvalue(r["auc_c"], r["se_c"], t)[0], t)[0]) for t in TAU_GRID}
        pa_raw = {t: float(core.abs_pvalue(r["auc_c"], r["se_c"], t)[0][0]) for t in TAU_GRID}
        ok = [t for t in TAU_GRID if pa[t] <= 0.025]
        rec.update({"inside_envelope": bool(st["inside"][0]), "p_cal": float(st["p_cal"][0]), "p_bb_strict": float(st["p_bb"][0]),
                    "p_plugin_hat": float(st["p_plug"][0]), "p_envelope": float(st["p_env"][0]), "p_t_ref": float(st["p_t"][0]),
                    "p_abs_raw_by_tau": pa_raw, "p_abs_cal_by_tau": pa, "critical_tau_0025": max(ok) if ok else None,
                    "degrade_flag": bool(st["degrade_flag"][0])})
    else:   # R_U: AUROC estimable, not eligible for a decision; nothing calibrated; p_raw kept as descriptive only
        rec["p_raw_note"] = "descriptive only: site not eligible (smaller class < 15); not part of any testing family"
        st = {k: np.array([1.0]) for k in ("p_raw", "p_t", "p_cal", "p_bb", "p_env", "p_plug", f"p_abs_cal_{TAU}")}
        st.update({"inside": np.array([False]), "degrade_flag": np.array([False])})
    op = {}
    for name, scores, thr in (("candidate", sc, THR["candidate"]), ("incumbent", s0, THR["incumbent"])):
        tp = int(((scores >= thr) & y).sum()); fn = int(((scores < thr) & y).sum())
        tn = int(((scores < thr) & ~y).sum()); fp = int(((scores >= thr) & ~y).sum())
        op[name] = {"threshold_fixed_on_development": thr, "sensitivity": tp / (tp + fn), "sensitivity_ci95": cp(tp, tp + fn),
                    "specificity": tn / (tn + fp), "specificity_ci95": cp(tn, tn + fp)}
    call_c, call_0 = sc >= THR["candidate"], s0 >= THR["incumbent"]
    op["sensitivity_difference"] = newcombe_paired(call_c[y], call_0[y])
    op["specificity_difference"] = newcombe_paired(~call_c[~y], ~call_0[~y])
    op["per_100_with_outcome_additional_missed"] = -100 * op["sensitivity_difference"]["difference"]
    op["per_100_without_outcome_additional_false_positive"] = -100 * op["specificity_difference"]["difference"]
    rec["operating_point"] = op
    return rec, st, d_


def analyse(df, label):
    recs, sts, draws, elig = {}, [], [], []
    for site in SITES:
        rec, st, d_ = site_block(df[df.site_id == site])
        rec["site"] = site
        recs[site] = rec
        if st is None:      # R_N: dummy statistics so that the policy arrays keep one column per site
            st = {k: np.array([1.0]) for k in ("p_raw", "p_t", "p_cal", "p_bb", "p_env", "p_plug", f"p_abs_cal_{TAU}")}
            st.update({"inside": np.array([False]), "degrade_flag": np.array([False])})
        sts.append(st); elig.append(rec["screen"]); draws.append(d_)
    pol = policies.apply_policies(sts, elig, alpha=ALPHA, alpha_eff=ALPHA_EFF, tau=TAU,
                                  pooled_p=policies.pooled_pvalue([d for d in draws if d is not None], MARGIN))
    pol = {k: dict(zip(SITES, (bool(x) for x in v[0]))) for k, v in pol.items()}
    eligible = [s for s in SITES if recs[s]["screen"] == "ELIGIBLE"]
    # Holm-adjusted p-values over the eligible family, and decision states
    adj_raw = dict(zip(eligible, holm_adjusted([recs[s]["p_raw"] for s in eligible]))) if eligible else {}
    in_env = [s for s in eligible if recs[s]["inside_envelope"]]
    adj_cal = dict(zip(in_env, holm_adjusted([recs[s]["p_cal"] for s in in_env]))) if in_env else {}
    for s in SITES:
        e = recs[s]
        if e["screen"] in ("R_N", "R_U"):
            e["decision_original"] = e["decision_revised"] = e["decision_revised_joint_tau070"] = e["screen"]
            continue
        e["holm_adjusted_p_original"] = float(adj_raw[s])
        e["decision_original"] = "A" if pol["P4_holm_025"][s] else ("R_D" if e["degrade_flag"] else "R_I")
        if not e["inside_envelope"]:
            e["decision_revised"] = e["decision_revised_joint_tau070"] = "R_V"
            continue
        e["holm_adjusted_p_calibrated"] = float(adj_cal[s])
        e["decision_revised"] = "RELEASE" if pol["P5_cal_holm"][s] else ("R_D" if e["degrade_flag"] else "R_I")
        e["decision_revised_joint_tau070"] = ("RELEASE" if pol["P6_cal_holm_abs"][s] else
                                              ("R_C" if pol["P5_cal_holm"][s] else e["decision_revised"]))
    # critical margins over the eligible family (raw p; E6 logic)
    grid = np.round(np.arange(0.0, 0.2001, 0.0005), 4)
    crit = {}
    for name, a, kind in (("P4_holm_025", 0.025, "holm"), ("P3_holm_05", 0.05, "holm"), ("bonf_025", 0.025, "bonf")):
        res = {s: None for s in eligible}
        for dl in grid:
            p = np.array([[1 - core.ndtr((recs[s]["delta"] + dl) / recs[s]["se_delta"]) for s in eligible]])
            rej = policies.holm(p, a, np.ones_like(p, bool))[0] if kind == "holm" else (p[0] <= a / len(eligible))
            for i, s in enumerate(eligible):
                if rej[i] and res[s] is None:
                    res[s] = float(dl)
        crit[name] = res
    pooled = {"all_sites_with_both_classes": [s for s in SITES if draws[SITES.index(s)] is not None],
              "p_all_sites_with_both_classes": float(policies.pooled_pvalue([d for d in draws if d is not None], MARGIN)[0]),
              "p_RUMC_PCNN": float(policies.pooled_pvalue([draws[0], draws[1]], MARGIN)[0])}
    return {"label": label, "sites": recs, "eligible_family": eligible, "policies": pol,
            "critical_margins_raw": crit, "pooled": pooled}


# ----------------------------------------------------------------- reproduction check R4
def compare(a, b, path, out, tol=1e-9):
    if isinstance(b, dict):
        for k in b:
            if k == "threshold_fixed_on_development":
                continue
            ka = k if k in a else (float(k) if isinstance(k, str) and k.replace(".", "", 1).isdigit() and float(k) in a else None)
            if ka is None:
                out.append(f"{path}.{k}: missing"); continue
            compare(a[ka], b[k], f"{path}.{k}", out, tol)
    elif isinstance(b, list):
        if not isinstance(a, list) or len(a) != len(b):
            out.append(f"{path}: list mismatch"); return
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, f"{path}[{i}]", out, tol)
    elif isinstance(b, float) and b is not None and not isinstance(b, bool):
        if a is None or abs(float(a) - b) > tol:
            out.append(f"{path}: {a} vs {b}")
    elif a != b:
        out.append(f"{path}: {a} vs {b}")


def check_r4(res140):
    e6 = json.load(open(REF_E6))
    e7 = json.load(open(REF_E7))
    diffs = []
    for s in e6["sites"]:
        mine = dict(res140["sites"][s["site"]])
        mine_op = mine.pop("operating_point")
        ref = {k: v for k, v in s.items() if k != "operating_point"}
        compare(mine, ref, f"e6.{s['site']}", diffs)
        compare({m: mine_op[m] for m in ("candidate", "incumbent")}, s["operating_point"], f"e6.{s['site']}.operating_point", diffs)
    for k, v in e6["policies_RUMC_PCNN"].items():
        mine = [res140["policies"][k]["RUMC"], res140["policies"][k]["PCNN"]]
        if mine != v:
            diffs.append(f"e6.policies.{k}: {mine} vs {v}")
    compare(res140["critical_margins_raw"], e6["critical_margins_raw"], "e6.critical_margins", diffs)
    compare(res140["pooled"]["p_RUMC_PCNN"], e6["pooled_p_RUMC_PCNN"], "e6.pooled", diffs)
    for s in e7["sites"]:
        op = res140["sites"][s["site"]]["operating_point"]
        for k in ("sensitivity_difference", "specificity_difference", "per_100_with_outcome_additional_missed",
                  "per_100_without_outcome_additional_false_positive"):
            compare(op[k], s[k], f"e7.{s['site']}.{k}", diffs)
    return {"n_differences_gt_1e-9": len(diffs), "differences": diffs[:50], "reproduced": len(diffs) == 0}


# ----------------------------------------------------------------- selection impact and repeated exams
def auc(pos, neg):
    return float(core.placement_values(np.asarray(pos)[None], np.asarray(neg)[None])[0][0])


def selection_impact(df, meta):
    m = df.merge(meta, on="case_id", how="left", validate="one_to_one")
    out = {}
    for site in ("RUMC", "ZGT"):
        s = m[m.site_id == site]
        neg = s[s.y_true == 0]
        rec = {"n_neg": int(len(neg))}
        for grp, flag in (("positives_with_human_delineation", True), ("positives_with_AI_delineation_only", False)):
            pos = s[(s.y_true == 1) & (s.human == flag)]
            rec[grp] = {"n": int(len(pos))}
            if len(pos):
                rec[grp]["auc_candidate_vs_all_site_negatives"] = auc(pos.candidate_y_score, neg.candidate_y_score)
                rec[grp]["auc_incumbent_vs_all_site_negatives"] = auc(pos.incumbent_y_score, neg.incumbent_y_score)
        out[site] = rec
    pos = m[m.y_true == 1]
    out["ISUP_ge3_share_all_sites"] = {
        "positives_with_human_delineation": {"n": int(pos.human.sum()), "share_isup_ge3": float((pos[pos.human].isup >= 3).mean())},
        "positives_with_AI_delineation_only": {"n": int((~pos.human).sum()), "share_isup_ge3": float((pos[~pos.human].isup >= 3).mean())}}
    return out


def dedup_sensitivity(df, meta, label):
    m = df.merge(meta, on="case_id", how="left", validate="one_to_one").sort_values(["patient_id", "mri_date", "case_id"])
    keep = m.drop_duplicates("patient_id", keep="first")
    out = {"label": label, "n_exams_removed": int(len(m) - len(keep))}
    elig = []
    for site in SITES:
        s = keep[keep.site_id == site]
        y = s.y_true.to_numpy().astype(bool)
        n_pos, n_neg = int(y.sum()), int((~y).sum())
        e = {"n_pos": n_pos, "n_neg": n_neg, "screen": policies.screen(n_pos, n_neg)}
        if e["screen"] == "ELIGIBLE":
            sc, s0 = s.candidate_y_score.to_numpy(float), s.incumbent_y_score.to_numpy(float)
            r = core.delong_paired(sc[y][None], sc[~y][None], s0[y][None], s0[~y][None])
            e.update({"delta": float(r["delta"][0]), "se_delta": float(r["se_delta"][0]),
                      "p_raw": float(core.ni_pvalue(r["delta"], r["se_delta"], MARGIN)[0][0])})
            elig.append(site)
        out[site] = e
    if elig:
        rej = policies.holm(np.array([[out[s]["p_raw"] for s in elig]]), ALPHA_EFF, np.ones((1, len(elig)), bool))[0]
        for s, r_ in zip(elig, rej):
            out[s]["released_original_procedure"] = bool(r_)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--original-joined", required=True, help="joined predictions, 140 original-cohort cases")
    ap.add_argument("--complete-joined", required=True, help="joined predictions, all 203 reserve cases")
    ap.add_argument("--cases", required=True, help="case metadata: case_id, patient_id, mri_date, human, isup")
    a = ap.parse_args()
    for f in ("full_reserve_aggregate.json", "reproduction_checks.json"):
        if os.path.exists(os.path.join(OUT, f)):
            raise SystemExit(f"{os.path.join(OUT, f)} exists; move it away before writing a new analysis")
    os.makedirs(OUT, exist_ok=True)
    meta = pd.read_csv(a.cases, dtype={"case_id": str, "patient_id": str, "mri_date": str})
    meta = pd.DataFrame({"case_id": meta.case_id, "patient_id": meta.patient_id, "mri_date": meta.mri_date,
                         "human": meta.human.astype(str).str.strip().str.lower().isin(["true", "1", "yes"]),
                         "isup": meta.isup.astype(int)})
    df140 = pd.read_csv(a.original_joined, dtype={"case_id": str})
    df203 = pd.read_csv(a.complete_joined, dtype={"case_id": str})
    assert len(df140) == 140 and len(df203) == 203

    checks = {"R3_original_analysis_code": {"run": False, "reason": "re-executes the earlier analysis code of the separate "
                                            "model-training project, which is not distributed"}}
    res140 = analyse(df140, "11 Aug 2026 predictions, 140 scored cases (historical analysis cohort)")
    checks["R4_e6_e7_reproduction"] = check_r4(res140)
    checks["input_sha256"] = {"original_joined": sha256(a.original_joined), "full_reserve_joined": sha256(a.complete_joined)}
    json.dump(checks, open(os.path.join(OUT, "reproduction_checks.json"), "w"), indent=1)
    if not checks["R4_e6_e7_reproduction"]["reproduced"]:
        print(json.dumps(checks, indent=1)); raise SystemExit("R4 failed: full-reserve output not written")

    res203 = analyse(df203, "complete reserve, 203 cases (post hoc)")
    res203["selection_impact"] = selection_impact(df203, meta)
    res203["repeated_exams_sensitivity"] = {"complete_reserve": dedup_sensitivity(df203, meta, "complete reserve"),
                                            "historical_140": dedup_sensitivity(df140, meta, "11 Aug 140 scored cases")}
    res203["historical_140_recomputed"] = {s: {k: v for k, v in res140["sites"][s].items() if k != "operating_point"} for s in SITES}
    res203["historical_140_policies"] = res140["policies"]
    res203["historical_140_critical_margins"] = res140["critical_margins_raw"]
    res203["development_thresholds"] = THR
    json.dump(res203, open(os.path.join(OUT, "full_reserve_aggregate.json"), "w"), indent=1, default=float)
    print(json.dumps(checks, indent=1))
    print("full-reserve aggregate written")


if __name__ == "__main__":
    main()
