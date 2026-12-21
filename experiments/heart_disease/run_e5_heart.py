"""E5 (protocol §7): Fed-Heart-Disease release study, plus the plasmode population used in E2/E3.

Usage: python3 -I run_e5_heart.py [plasmode|main|resplits]   (needs the UCI files: data/heart_disease/README.md)
"""
import json
import os
import sys

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold, train_test_split

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sitecal import calib, core, policies  # noqa: E402
from sitecal import paths as P  # noqa: E402
import flamby_split  # noqa: E402

RAW = P.legacy("07_CLINICAL_VALIDATION", "fed_heart_disease", "raw_uci")
OUT = P.outdir("07_CLINICAL_VALIDATION", "fed_heart_disease", "results")
STORE = calib.TableStore(P.legacy("04_STATISTICAL_METHOD", "tables"))
C_GRID = [0.001, 0.01, 0.1, 1, 10, 100]
MARGIN, ALPHA, TAU = 0.05, 0.05, 0.70
SITES = ["cleveland", "hungarian", "switzerland", "va"]
TAU_GRID = [0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90]


def features(d):
    return [c for c in d.columns if c not in ("centre", "set", "y")]


def fit_lr(X, y, seed=0):
    """L2 logistic regression; C by 5-fold stratified CV AUROC on the training data only."""
    mu, sd = X.mean(0), X.std(0, ddof=0) + 1e-9
    Z = (X - mu) / sd
    skf = StratifiedKFold(5, shuffle=True, random_state=seed)
    best = None
    for C in C_GRID:
        aucs = []
        for tr, va in skf.split(Z, y):
            m = LogisticRegression(C=C, max_iter=5000).fit(Z[tr], y[tr])
            aucs.append(roc_auc_score(y[va], m.predict_proba(Z[va])[:, 1]))
        if best is None or np.mean(aucs) > best[1]:
            best = (C, float(np.mean(aucs)))
    model = LogisticRegression(C=best[0], max_iter=5000).fit(Z, y)
    return {"model": model, "mu": mu, "sd": sd, "C": best[0], "cv_auc": best[1]}


def score(fit, X):
    return fit["model"].predict_proba((X - fit["mu"]) / fit["sd"])[:, 1]


def build_models(d):
    F = features(d)
    tr = d[d.set == "train"]
    clev = tr[tr.centre == "cleveland"]
    inc = fit_lr(clev[F].to_numpy(float), clev.y.to_numpy())
    cand = fit_lr(tr[F].to_numpy(float), tr.y.to_numpy())
    return inc, cand


def site_eval(d, inc, cand):
    """Release analysis on each centre's held-out test split (one 'trial', B = 1)."""
    F = features(d)
    te = d[d.set == "test"]
    rows, stats_list, elig, draws = [], [], [], []
    for c in SITES:
        s = te[te.centre == c]
        y = s.y.to_numpy().astype(bool)
        sc, s0 = score(cand, s[F].to_numpy(float)), score(inc, s[F].to_numpy(float))
        n_pos, n_neg = int(y.sum()), int((~y).sum())
        e = policies.screen(n_pos, n_neg)
        row = {"site": flamby_split.NAMES[c], "n_pos": n_pos, "n_neg": n_neg, "screen": e}
        if n_pos > 0 and n_neg > 0:
            d_ = (sc[y][None], sc[~y][None], s0[y][None], s0[~y][None])
            draws.append(d_)
            r = core.delong_paired(*d_)
            lo_c, hi_c = core.auc_logit_interval(r["auc_c"], r["se_c"], 1.959963984540054)
            lo_0, hi_0 = core.auc_logit_interval(r["auc_0"], r["se_0"], 1.959963984540054)
            p_raw = core.ni_pvalue(r["delta"], r["se_delta"], MARGIN)[0]
            rho, zb, sez = core.within_class_rho(*d_) if min(n_pos, n_neg) > 3 else (np.array([np.nan]),) * 3
            ties = float(np.mean([len(np.unique(a)) < len(a) for a in (sc, s0)]))
            row.update({"auc_candidate": float(r["auc_c"][0]), "auc_candidate_ci95": [float(lo_c[0]), float(hi_c[0])],
                        "auc_incumbent": float(r["auc_0"][0]), "auc_incumbent_ci95": [float(lo_0[0]), float(hi_0[0])],
                        "delta": float(r["delta"][0]), "se_delta": float(r["se_delta"][0]),
                        "delta_ci95": [float(r["delta"][0] - 1.96 * r["se_delta"][0]), float(r["delta"][0] + 1.96 * r["se_delta"][0])],
                        "p_raw": float(p_raw[0]), "rho_hat": float(np.atleast_1d(rho)[0]), "any_tied_scores": ties})
        if e == "ELIGIBLE":
            st = policies.site_statistics([d_], MARGIN, STORE, taus=(TAU,))[0]
            for k in ("p_cal", "p_bb", "p_plug", "p_env", "p_t", f"p_abs_cal_{TAU}"):
                row[k] = float(np.atleast_1d(st[k])[0])
            row["inside_envelope"] = bool(st["inside"][0])
            # calibrated absolute p over the tau grid; critical tau = largest tau with p_abs,cal <= 0.025
            at = STORE.abs(n_pos, n_neg)
            pa = {t: float(at.calibrated(core.abs_pvalue(r["auc_c"], r["se_c"], t)[0], t)[0]) for t in TAU_GRID}
            row["p_abs_cal_by_tau"] = pa
            ok = [t for t in TAU_GRID if pa[t] <= 0.025]
            row["critical_tau_0025"] = max(ok) if ok else None
            stats_list.append(st)
            elig.append(e)
        rows.append(row)
    # policies on eligible sites only (ineligible sites are retained by every site-level policy)
    pol = {}
    if stats_list:
        pooled = policies.pooled_pvalue(draws, MARGIN)
        pol = policies.apply_policies(stats_list, elig, alpha=ALPHA, tau=TAU, pooled_p=pooled)
        pol = {k: v[0].tolist() for k, v in pol.items()}
        all_elig = all(r["screen"] == "ELIGIBLE" for r in rows)
        for k in ("P0a_allsites_matched", "P0b_allsites_own", "P0c_allsites_cal"):
            if not all_elig:
                pol[k] = [False] * len(stats_list)          # all-sites rules cannot release when any site is untestable
        pol["_pooled_p"] = float(pooled[0])
        pol["_eligible_sites"] = [r["site"] for r in rows if r["screen"] == "ELIGIBLE"]
    return rows, pol


def critical_margins(rows):
    """Smallest margin delta at which each eligible site is released under raw Holm at alpha_eff=0.025 and 0.05."""
    el = [r for r in rows if r["screen"] == "ELIGIBLE"]
    out = {}
    grid = np.round(np.arange(0.0, 0.2001, 0.0005), 4)
    for a in (0.025, 0.05):
        res = {r["site"]: None for r in el}
        for dl in grid:
            p = np.array([[1 - core.ndtr((r["delta"] + dl) / r["se_delta"]) for r in el]])
            rej = policies.holm(p, a, np.ones_like(p, bool))[0]
            for i, r in enumerate(el):
                if rej[i] and res[r["site"]] is None:
                    res[r["site"]] = float(dl)
        out[f"holm_{a}"] = res
    return out


def main():
    d = flamby_split.load(RAW)
    inc, cand = build_models(d)
    rows, pol = site_eval(d, inc, cand)
    res = {"incumbent": {"trained_on": "Cleveland training split", "C": inc["C"], "cv_auc": inc["cv_auc"]},
           "candidate": {"trained_on": "pooled training splits of all four centres", "C": cand["C"], "cv_auc": cand["cv_auc"]},
           "sites": rows, "policies": pol, "critical_margins_raw": critical_margins(rows),
           "margin": MARGIN, "alpha": ALPHA, "tau_hypothetical": TAU}
    json.dump(res, open(os.path.join(OUT, "e5_heart_main.json"), "w"), indent=1, default=float)
    print(json.dumps({"incumbent": res["incumbent"], "candidate": res["candidate"]}, default=float))
    for r in rows:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k not in ("p_abs_cal_by_tau",)})
    print({k: v for k, v in pol.items()})
    print(res["critical_margins_raw"])


def resplits(n_rep=200):
    """Descriptive split-variation analysis: per-centre stratified 66/34 resplits, models refitted each time."""
    base = flamby_split.load(RAW)
    tally = {}
    for seed in range(1, n_rep + 1):
        d = base.copy()
        for c in SITES:
            idx = np.where(d.centre == c)[0]
            y = d.y.to_numpy()[idx]
            strat = y if (len(np.unique(y)) > 1 and min(np.bincount(y)) > 2) else None
            itr, ite = train_test_split(np.arange(len(idx)), test_size=0.34, train_size=0.66, random_state=seed, shuffle=True, stratify=strat)
            s = np.array(["train"] * len(idx), dtype=object); s[ite] = "test"
            d.loc[d.index[idx], "set"] = s
        inc, cand = build_models(d)
        rows, pol = site_eval(d, inc, cand)
        el = pol.get("_eligible_sites", [])
        for name, rel in pol.items():
            if name.startswith("_"):
                continue
            for site, v in zip(el, rel):
                tally.setdefault(name, {}).setdefault(site, 0)
                tally[name][site] += int(bool(v))
        for r in rows:
            key = r["site"]
            tally.setdefault("_screen", {}).setdefault(key, {}).setdefault(r["screen"], 0)
            tally["_screen"][key][r["screen"]] += 1
            if "delta" in r:
                tally.setdefault("_delta", {}).setdefault(key, []).append(r["delta"])
                tally.setdefault("_auc_c", {}).setdefault(key, []).append(r["auc_candidate"])
        if seed % 20 == 0:
            print("resplit", seed, flush=True)
    summ = {"n_rep": n_rep, "release_frequency": {k: {s: v / n_rep for s, v in d_.items()} for k, d_ in tally.items() if not k.startswith("_")},
            "screen": tally["_screen"],
            "delta_quantiles": {s: np.quantile(v, [0.05, 0.25, 0.5, 0.75, 0.95]).tolist() for s, v in tally["_delta"].items()},
            "auc_candidate_quantiles": {s: np.quantile(v, [0.05, 0.5, 0.95]).tolist() for s, v in tally["_auc_c"].items()}}
    json.dump(summ, open(os.path.join(OUT, "e5_heart_resplits.json"), "w"), indent=1)
    print(json.dumps(summ["release_frequency"], indent=0)[:2000])


def plasmode_population():
    """Paired out-of-fold scores on all 740 records (protocol §4), saved for the plasmode mechanism."""
    d = flamby_split.load(RAW)
    F = features(d)
    X, y = d[F].to_numpy(float), d.y.to_numpy()
    s_inc, s_cand = np.zeros(len(y)), np.zeros(len(y))
    for tr, va in StratifiedKFold(5, shuffle=True, random_state=0).split(X, y):
        mu, sd = X[tr].mean(0), X[tr].std(0) + 1e-9
        lr = LogisticRegression(C=0.01, max_iter=5000).fit((X[tr] - mu) / sd, y[tr])
        s_inc[va] = lr.predict_proba((X[va] - mu) / sd)[:, 1]
        gb = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.05, max_iter=200, random_state=0).fit(X[tr], y[tr])
        s_cand[va] = gb.predict_proba(X[va])[:, 1]
    np.savez_compressed(os.path.join(OUT, "plasmode_population.npz"), score_incumbent=s_inc, score_candidate=s_cand, y=y)
    print("plasmode population: n =", len(y), "positives =", int(y.sum()),
          "AUROC inc/cand =", round(roc_auc_score(y, s_inc), 4), round(roc_auc_score(y, s_cand), 4))


if __name__ == "__main__":
    P.require_heart_data()
    mode = sys.argv[1] if len(sys.argv) > 1 else "main"
    {"plasmode": plasmode_population, "main": main, "resplits": resplits}[mode]()
