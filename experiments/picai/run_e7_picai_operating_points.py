"""E7.10 (Protocol 2): PI-CAI operating points with paired differences; aggregate only.

Reads the patient-level joined predictions (the E6 input; restricted, not distributed with this code). At the thresholds
fixed on development data, writes each model's sensitivity and specificity with exact 95% intervals and the paired
differences (candidate - incumbent) with Newcombe's hybrid score interval for paired proportions (method 10, Stat Med 1998)
to data/picai_aggregates/operating_points/e7_10_picai_operating_points.json. Run run_e6_picai.py on the same file first.
No case identifiers, discordant counts or other small-cell tables are written. Input format: docs/PICAI_INPUTS.md.
Usage: python3 -I experiments/picai/run_e7_picai_operating_points.py <joined_predictions.csv>
"""
import hashlib, json, os, sys
import numpy as np
import pandas as pd
from scipy import stats

from sitecal import paths as P  # noqa: E402

CSV = sys.argv[1]
OUT = P.legacy("12_E7_POST_REVIEW", "e7_10_picai_oppoints")
Z = 1.959963984540054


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
    """Difference mean(x1) - mean(x2) of paired binary outcomes with Newcombe's method-10 interval."""
    x1, x2 = np.asarray(x1, bool), np.asarray(x2, bool)
    n = len(x1)
    a = int((x1 & x2).sum()); b = int((x1 & ~x2).sum()); c = int((~x1 & x2).sum()); d = int((~x1 & ~x2).sum())
    p1, p2 = (a + b) / n, (a + c) / n
    l1, u1 = wilson(a + b, n); l2, u2 = wilson(a + c, n)
    den = np.sqrt(float((a + b) * (c + d) * (a + c) * (b + d)))
    num = a * d - b * c
    if num > 0:                                       # method 10 uses the continuity-corrected phi (Newcombe 1998, p. 2639)
        num = max(num - n / 2, 0.0)
    phi = num / den if den > 0 else 0.0
    dl = np.sqrt(max((p1 - l1) ** 2 - 2 * phi * (p1 - l1) * (u2 - p2) + (u2 - p2) ** 2, 0.0))
    de = np.sqrt(max((u1 - p1) ** 2 - 2 * phi * (u1 - p1) * (p2 - l2) + (p2 - l2) ** 2, 0.0))
    D = p1 - p2
    return {"difference": float(D), "ci95": [float(D - dl), float(D + de)]}


if __name__ == "__main__":
    if os.path.exists(os.path.join(OUT, "e7_10_picai_operating_points.json")):
        raise SystemExit(f"{os.path.join(OUT, 'e7_10_picai_operating_points.json')} exists; move it away before writing a new analysis")
    sha = hashlib.sha256(open(CSV, "rb").read()).hexdigest()
    if not sha.startswith("b4d2435f"):
        print("note: this input is not the file analysed in the article (SHA-256 prefix b4d2435f); E6 must use the same file")
    dev = json.load(open(P.legacy("07_CLINICAL_VALIDATION", "picai_dev_aggregates.json")))
    thr = dev["threshold_90pct_dev_sensitivity"]
    e6 = {s["site"]: s for s in json.load(open(P.legacy("07_CLINICAL_VALIDATION", "picai_aggregate", "e6_picai_aggregate.json")))["sites"]}
    df = pd.read_csv(CSV)
    res = {"label": "E7.10 POST-REVIEW RETROSPECTIVE ANALYSIS OF THE PREVIOUSLY EXAMINED RESERVE (aggregate only)",
           "input_sha256_prefix": sha[:8], "thresholds_fixed_on_development": thr, "sites": []}
    for site in ["RUMC", "PCNN"]:
        s = df[df.site_id == site]
        y = s.y_true.to_numpy().astype(int).astype(bool)
        call_c = s.candidate_y_score.to_numpy(float) >= thr["candidate"]
        call_0 = s.incumbent_y_score.to_numpy(float) >= thr["incumbent"]
        n_pos, n_neg = int(y.sum()), int((~y).sum())
        rec = {"site": site, "n_pos": n_pos, "n_neg": n_neg}
        for name, call in (("candidate", call_c), ("incumbent", call_0)):
            tp, tn = int((call & y).sum()), int((~call & ~y).sum())
            rec[name] = {"sensitivity": tp / n_pos, "sensitivity_ci95_exact": cp(tp, n_pos),
                         "specificity": tn / n_neg, "specificity_ci95_exact": cp(tn, n_neg)}
            ref = e6[site]["operating_point"][name]
            assert abs(rec[name]["sensitivity"] - ref["sensitivity"]) < 1e-12 and abs(rec[name]["specificity"] - ref["specificity"]) < 1e-12
        rec["sensitivity_difference"] = newcombe_paired(call_c[y], call_0[y])
        rec["specificity_difference"] = newcombe_paired(~call_c[~y], ~call_0[~y])
        rec["per_100_with_outcome_additional_missed"] = -100 * rec["sensitivity_difference"]["difference"]
        rec["per_100_without_outcome_additional_false_positive"] = -100 * rec["specificity_difference"]["difference"]
        res["sites"].append(rec)
    os.makedirs(OUT, exist_ok=True)
    json.dump(res, open(os.path.join(OUT, "e7_10_picai_operating_points.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
