"""PI-CAI development-set aggregates, computed once from the development predictions of the two research models
(restricted; not distributed with this code; input format: docs/PICAI_INPUTS.md).

Output (stdout, aggregate only): per-site class counts, within-class normal-score correlations, tie fractions, and the
threshold giving 90% sensitivity among development positives; saved as
data/picai_aggregates/development/picai_dev_aggregates.json, which run_e6_picai.py reads. No patient-level output.
Usage: python3 -I experiments/picai/picai_development_aggregates.py <candidate_dev.csv> <incumbent_dev.csv> > picai_dev_aggregates.json
"""
import csv, json, statistics, sys
nd = statistics.NormalDist()
def load(p):
    with open(p) as f:
        return {r["case_id"]: (r["site_id"], int(float(r["y_true"])), float(r["y_score"])) for r in csv.DictReader(f)}
c = load(sys.argv[1])   # candidate model, development predictions
i = load(sys.argv[2])   # incumbent model, development predictions
keys = [k for k in c if k in i and c[k][0] == i[k][0] and c[k][1] == i[k][1]]
def ranks(v):
    order = sorted(range(len(v)), key=lambda j: v[j]); r = [0.0] * len(v); j = 0
    while j < len(v):
        k = j
        while k + 1 < len(v) and v[order[k + 1]] == v[order[j]]: k += 1
        for t in range(j, k + 1): r[order[t]] = (j + k) / 2 + 1
        j = k + 1
    return r
def nscorr(a, b):
    n = len(a); ra, rb = ranks(a), ranks(b)
    sa = [nd.inv_cdf((x - 0.5) / n) for x in ra]; sb = [nd.inv_cdf((x - 0.5) / n) for x in rb]
    ma, mb = sum(sa) / n, sum(sb) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(sa, sb)); den = (sum((x - ma) ** 2 for x in sa) * sum((y - mb) ** 2 for y in sb)) ** 0.5
    return num / den if den > 0 else float("nan")
def thr90(scores):  # largest threshold t with share(score >= t) >= 0.90 among positives
    s = sorted(scores, reverse=True); k = max(1, int(-(-0.9 * len(s) // 1))); return s[k - 1]
out = {"n_joined": len(keys), "sites": {}}
pos_c = [c[k][2] for k in keys if c[k][1] == 1]; pos_i = [i[k][2] for k in keys if i[k][1] == 1]
out["threshold_90pct_dev_sensitivity"] = {"candidate": thr90(pos_c), "incumbent": thr90(pos_i), "n_dev_positives": len(pos_c)}
for site in sorted({c[k][0] for k in keys}):
    ks = [k for k in keys if c[k][0] == site]
    d = {}
    for lab, name in ((1, "pos"), (0, "neg")):
        kk = [k for k in ks if c[k][1] == lab]
        a = [c[k][2] for k in kk]; b = [i[k][2] for k in kk]
        d[f"n_{name}"] = len(kk)
        d[f"rho_ns_{name}"] = round(nscorr(a, b), 4) if len(kk) > 3 else None
        d[f"tie_frac_{name}_cand"] = round(1 - len(set(a)) / len(a), 4) if kk else None
        d[f"tie_frac_{name}_inc"] = round(1 - len(set(b)) / len(b), 4) if kk else None
    out["sites"][site] = d
print(json.dumps(out))
