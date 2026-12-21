"""E6 (Protocol 1, section 8): aggregate-only re-analysis of the PI-CAI reserve cases of the original cohort.

Reads the patient-level joined predictions of the two research models (restricted; not distributed with this code) and
saves ONLY site-level statistics (no case identifier, no row-level value) to
data/picai_aggregates/original_cohort/e6_picai_aggregate.json. The operating-point thresholds were fixed on development
data (90 % development sensitivity) and are read from data/picai_aggregates/development/picai_dev_aggregates.json
(written by picai_development_aggregates.py). Calibration tables: results/calibration_tables/ (`make protocol1`).
Input format: docs/PICAI_INPUTS.md.
Usage: python3 -I experiments/picai/run_e6_picai.py <joined_predictions.csv>
"""
import hashlib, json, os, sys
import numpy as np
import pandas as pd
from scipy import stats

from sitecal import calib, core, policies  # noqa: E402
from sitecal import paths as P  # noqa: E402

CSV = sys.argv[1]
OUT = P.legacy("07_CLINICAL_VALIDATION", "picai_aggregate")
if os.path.exists(os.path.join(OUT, "e6_picai_aggregate.json")):
    raise SystemExit(f"{os.path.join(OUT, 'e6_picai_aggregate.json')} exists; move it away before writing a new analysis")
STORE = calib.TableStore(P.legacy("04_STATISTICAL_METHOD", "tables"))
MARGIN, ALPHA, TAU = 0.05, 0.05, 0.70
TAU_GRID = [0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90]
dev = json.load(open(P.legacy("07_CLINICAL_VALIDATION", "picai_dev_aggregates.json")))
THR = dev["threshold_90pct_dev_sensitivity"]


def cp(k, n, conf=0.95):
    a = (1 - conf) / 2
    lo = 0.0 if k == 0 else stats.beta.ppf(a, k, n - k + 1)
    hi = 1.0 if k == n else stats.beta.ppf(1 - a, k + 1, n - k)
    return [float(lo), float(hi)]


df = pd.read_csv(CSV)
sites, stats_list, elig, draws = [], [], [], []
for site in ["RUMC", "PCNN"]:
    s = df[df.site_id == site]
    y = s.y_true.to_numpy().astype(int).astype(bool)
    sc, s0 = s.candidate_y_score.to_numpy(float), s.incumbent_y_score.to_numpy(float)
    d_ = (sc[y][None], sc[~y][None], s0[y][None], s0[~y][None])
    draws.append(d_)
    r = core.delong_paired(*d_)
    lo_c, hi_c = core.auc_logit_interval(r["auc_c"], r["se_c"], 1.959963984540054)
    lo_0, hi_0 = core.auc_logit_interval(r["auc_0"], r["se_0"], 1.959963984540054)
    p_raw = core.ni_pvalue(r["delta"], r["se_delta"], MARGIN)[0]
    rho, zb, sez = core.within_class_rho(*d_)
    st = policies.site_statistics([d_], MARGIN, STORE, taus=(TAU,))[0]
    at = STORE.abs(int(y.sum()), int((~y).sum()))
    pa = {t: float(at.calibrated(core.abs_pvalue(r["auc_c"], r["se_c"], t)[0], t)[0]) for t in TAU_GRID}
    pa_raw = {t: float(core.abs_pvalue(r["auc_c"], r["se_c"], t)[0][0]) for t in TAU_GRID}
    ok = [t for t in TAU_GRID if pa[t] <= 0.025]
    op = {}
    for name, scores, thr in (("candidate", sc, THR["candidate"]), ("incumbent", s0, THR["incumbent"])):
        tp = int(((scores >= thr) & y).sum()); fn = int(((scores < thr) & y).sum())
        tn = int(((scores < thr) & ~y).sum()); fp = int(((scores >= thr) & ~y).sum())
        op[name] = {"threshold_fixed_on_development": thr, "sensitivity": tp / (tp + fn), "sensitivity_ci95": cp(tp, tp + fn),
                    "specificity": tn / (tn + fp), "specificity_ci95": cp(tn, tn + fp)}
    def nsr(a, b):
        sa, sb = core.normal_scores(a[None]), core.normal_scores(b[None])
        return float(np.corrcoef(sa[0], sb[0])[0, 1])
    rec = {"site": site, "n_pos": int(y.sum()), "n_neg": int((~y).sum()), "screen": policies.screen(int(y.sum()), int((~y).sum())),
           "auc_candidate": float(r["auc_c"][0]), "auc_candidate_se_delong": float(r["se_c"][0]), "auc_candidate_ci95_logit": [float(lo_c[0]), float(hi_c[0])],
           "auc_incumbent": float(r["auc_0"][0]), "auc_incumbent_se_delong": float(r["se_0"][0]), "auc_incumbent_ci95_logit": [float(lo_0[0]), float(hi_0[0])],
           "delta": float(r["delta"][0]), "se_delta": float(r["se_delta"][0]), "corr_auc_estimates": float(r["cov"][0] / (r["se_c"][0] * r["se_0"][0])),
           "p_raw": float(p_raw[0]), "rho_hat_pooled_within_class": float(rho[0]),
           "rho_ci95": [float(np.tanh(zb[0] - 1.96 * sez)), float(np.tanh(zb[0] + 1.96 * sez))],
           "rho_ns_positives": nsr(sc[y], s0[y]), "rho_ns_negatives": nsr(sc[~y], s0[~y]),
           "tie_fraction_candidate": float(1 - len(np.unique(sc)) / len(sc)), "tie_fraction_incumbent": float(1 - len(np.unique(s0)) / len(s0)),
           "inside_envelope": bool(st["inside"][0]), "p_cal": float(st["p_cal"][0]), "p_bb_strict": float(st["p_bb"][0]),
           "p_plugin_hat": float(st["p_plug"][0]), "p_envelope": float(st["p_env"][0]), "p_t_ref": float(st["p_t"][0]),
           "p_abs_raw_by_tau": pa_raw, "p_abs_cal_by_tau": pa, "critical_tau_0025": max(ok) if ok else None,
           "operating_point": op}
    sites.append(rec); stats_list.append(st); elig.append(rec["screen"])
pooled = policies.pooled_pvalue(draws, MARGIN)
pol = policies.apply_policies(stats_list, elig, alpha=ALPHA, tau=TAU, pooled_p=pooled)
pol = {k: v[0].tolist() for k, v in pol.items()}
for k in ("P0a_allsites_matched", "P0b_allsites_own", "P0c_allsites_cal"):
    pol[k] = [False, False]                     # ZGT (R_N) is a participating site, so all-sites rules cannot release
# critical margins (raw p; Holm 0.025 = original rule, Holm 0.05 nominal, Bonferroni 0.025)
grid = np.round(np.arange(0.0, 0.2001, 0.0005), 4)
crit = {}
for name, a, kind in (("P4_holm_025", 0.025, "holm"), ("P3_holm_05", 0.05, "holm"), ("bonf_025", 0.025, "bonf")):
    res = {s["site"]: None for s in sites}
    for dl in grid:
        p = np.array([[1 - core.ndtr((s["delta"] + dl) / s["se_delta"]) for s in sites]])
        rej = policies.holm(p, a, np.ones_like(p, bool))[0] if kind == "holm" else (p[0] <= a / 2)
        for i, s in enumerate(sites):
            if rej[i] and res[s["site"]] is None:
                res[s["site"]] = float(dl)
    crit[name] = res
out = {"label": "POST-REVIEW RETROSPECTIVE ANALYSIS OF THE PREVIOUSLY EXAMINED RESERVE (aggregate only)",
       "input_sha256_prefix": hashlib.sha256(open(CSV, "rb").read()).hexdigest()[:8], "sites": sites, "ZGT": {"n_pos": 0, "n_neg": 37, "screen": "R_N", "note": "not scored (assigned R_N before scoring)"},
       "pooled_p_RUMC_PCNN": float(pooled[0]), "policies_RUMC_PCNN": pol, "critical_margins_raw": crit,
       "development_aggregates": dev}
os.makedirs(OUT, exist_ok=True)
json.dump(out, open(os.path.join(OUT, "e6_picai_aggregate.json"), "w"), indent=1)
for s in sites:
    print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items() if k not in ("p_abs_raw_by_tau", "operating_point")})
    print("  operating point:", {m: {kk: (round(vv, 3) if isinstance(vv, float) else [round(x, 3) for x in vv] if isinstance(vv, list) else vv) for kk, vv in o.items()} for m, o in s["operating_point"].items()})
print("policies:", pol)
print("critical margins:", crit)
