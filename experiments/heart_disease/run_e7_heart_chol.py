"""E7.9 (protocol PU01-R1-E7 v1.0): Fed-Heart-Disease sensitivity analysis for cholesterol recorded as 0.

Variant 'impute': cholesterol = 0 is treated as missing and imputed with the median of the observed values in that
split's training data. Variant 'drop': cholesterol is removed from both models. Everything else is E5 (run_e5_heart.py,
imported unchanged): models, tuning, test splits, policies, critical tau; official split and resplit seeds 1-200.
Usage: python3 -I run_e7_heart_chol.py <workspace_root>
"""
import json, os, sys
import numpy as np
from sklearn.model_selection import train_test_split

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_e5_heart as e5  # noqa: E402
import flamby_split  # noqa: E402
from sitecal import paths as P  # noqa: E402
OUT = P.outdir("12_E7_POST_REVIEW", "e7_9_heart_chol")


def transform(d, variant):
    d = d.copy()
    if variant == "impute":
        med = float(d.loc[(d.set == "train") & (d.chol > 0), "chol"].median())
        d.loc[d.chol == 0, "chol"] = med
        return d, med
    if variant == "drop":
        return d.drop(columns=["chol"]), None
    raise ValueError(variant)


def zero_counts(d):
    return {flamby_split.NAMES[c]: {s: {"n": int(((d.centre == c) & (d.set == s)).sum()),
                                        "chol_zero": int(((d.centre == c) & (d.set == s) & (d.chol == 0)).sum())}
                                    for s in ("train", "test")} for c in e5.SITES}


def official(variant):
    d, med = transform(flamby_split.load(e5.RAW), variant)
    inc, cand = e5.build_models(d)
    rows, pol = e5.site_eval(d, inc, cand)
    return {"imputed_value": med, "incumbent": {"C": inc["C"], "cv_auc": inc["cv_auc"]}, "candidate": {"C": cand["C"], "cv_auc": cand["cv_auc"]},
            "sites": rows, "policies": pol, "critical_margins_raw": e5.critical_margins(rows)}


def resplits(variant, seeds=range(1, 201)):
    """As run_e5_heart.resplits, with the cholesterol transformation applied after each split is drawn."""
    base = flamby_split.load(e5.RAW)
    tally = {}
    n_rep = len(seeds)
    for seed in seeds:
        d = base.copy()
        for c in e5.SITES:
            idx = np.where(d.centre == c)[0]
            y = d.y.to_numpy()[idx]
            strat = y if (len(np.unique(y)) > 1 and min(np.bincount(y)) > 2) else None
            itr, ite = train_test_split(np.arange(len(idx)), test_size=0.34, train_size=0.66, random_state=seed, shuffle=True, stratify=strat)
            s = np.array(["train"] * len(idx), dtype=object); s[ite] = "test"
            d.loc[d.index[idx], "set"] = s
        d, _ = transform(d, variant)
        inc, cand = e5.build_models(d)
        rows, pol = e5.site_eval(d, inc, cand)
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
        if seed % 50 == 0:
            print(variant, "resplit", seed, flush=True)
    return {"n_rep": n_rep, "release_frequency": {k: {s: v / n_rep for s, v in d_.items()} for k, d_ in tally.items() if not k.startswith("_")},
            "screen": tally["_screen"],
            "delta_quantiles": {s: np.quantile(v, [0.05, 0.25, 0.5, 0.75, 0.95]).tolist() for s, v in tally["_delta"].items()}}


if __name__ == "__main__":
    e5.P.require_heart_data()
    res = {"label": "E7.9 post-review sensitivity analysis (public data)", "chol_zero_counts_official_split": zero_counts(flamby_split.load(e5.RAW))}
    for v in ("impute", "drop"):
        res[v] = {"official_split": official(v), "resplits": resplits(v)}
        print(v, json.dumps(res[v]["official_split"]["policies"], default=float)[:600], flush=True)
    json.dump(res, open(os.path.join(OUT, "e7_9_heart_chol.json"), "w"), indent=1, default=float)
    print(json.dumps(res["chol_zero_counts_official_split"]))
