"""Site evidence profiles: protocol 16_CLINICAL_AI_SPRINT/research/PROTOCOL_SITE_EVIDENCE_PROFILES.md.

For five profiles (incumbent AUROC, within-class correlation, n-/n+ ratio) and events n+ in {11,...,120}:
 1. actual-to-nominal rejection rate of the uncalibrated paired DeLong NI test at the margin (60,000 null replicates);
 2. release probability of the calibrated test (critical value = alpha-quantile of the null p-values at the profile's true
    nuisance values, "oracle" planning approximation) for Delta = 0 and +0.05, alpha in {0.05/3, 0.05} (20,000 replicates);
 3. events needed for 80% release probability (log-linear interpolation);
 4. check: full plug-in procedure (archived 32x76 table, nuisance estimated per replicate) versus the oracle value at RUMC.
Binormal model (calibration family) only. Usage: python3 -I run_site_evidence_profiles.py <workers>
"""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); METHOD = os.path.dirname(HERE); ROOT = os.path.dirname(METHOD)
from sitecal import calib, core, dgp  # noqa: E402
from sitecal import paths as P  # noqa: E402

SEED, M_NULL, M_ALT, MARGIN = 20261119, 60000, 20000, 0.05
OUT = P.legacy("16_CLINICAL_AI_SPRINT", "research", "site_evidence_profiles")
PROFILES = [  # name, incumbent AUROC, correlation, n_neg per n_pos
    ("RUMC", 0.70, 0.84, 76 / 32), ("PCNN", 0.55, 0.90, 32 / 15), ("ZGT", 0.83, 0.91, 37 / 11),
    ("Mature model, incremental update", 0.88, 0.92, 76 / 17), ("Mature model, less correlated update", 0.88, 0.50, 76 / 17)]
NPOS = [11, 15, 20, 30, 40, 60, 80, 120]
LEVELS = {"0.005": 0.005, "0.05/3": 0.05 / 3, "0.05": 0.05}
ALPHAS = {"0.05/3": 0.05 / 3, "0.05": 0.05}
DELTAS = {"equal (0)": 0.0, "better (+0.05)": 0.05}


def pvals(rng, n_pos, n_neg, a0, rho, delta, M, chunk=2000):
    spec = dgp.make_spec("binormal_gauss", a0, delta, rho)
    out, done = np.empty(M), 0
    while done < M:
        b = min(chunk, M - done)
        pc, nc, p0, n0 = dgp.simulate_site(rng, b, n_pos, n_neg, spec)
        r = core.delong_paired(pc, nc, p0, n0)
        out[done:done + b] = core.ni_pvalue(r["delta"], r["se_delta"], MARGIN)[0]
        done += b
    return out


def cell(job):
    k, (name, a0, rho, ratio), n_pos = job
    n_neg = int(round(ratio * n_pos)); t0 = time.time()
    p0 = np.sort(pvals(np.random.default_rng([SEED, k, n_pos, 0]), n_pos, n_neg, a0, rho, -MARGIN, M_NULL))
    res = {"profile": name, "a0": a0, "rho": rho, "n_pos": n_pos, "n_neg": n_neg,
           "ratio_uncalibrated": {lab: float(np.mean(p0 <= u) / u) for lab, u in LEVELS.items()},
           "crit": {lab: float(np.quantile(p0, a)) for lab, a in ALPHAS.items()}, "release": {}}
    for j, (dlab, d) in enumerate(DELTAS.items(), start=1):
        p1 = pvals(np.random.default_rng([SEED, k, n_pos, j]), n_pos, n_neg, a0, rho, d, M_ALT)
        res["release"][dlab] = {lab: float(np.mean(p1 <= res["crit"][lab])) for lab in ALPHAS}
    res["seconds"] = time.time() - t0
    return res


def plugin_check():
    """RUMC design 32/76: full plug-in procedure with the archived table versus the oracle critical value."""
    tab = calib.TableStore(P.legacy("04_STATISTICAL_METHOD", "tables")).ni(32, 76, MARGIN)
    out = {}
    for j, (dlab, d) in enumerate(DELTAS.items(), start=1):
        rng = np.random.default_rng([SEED, 99, 32, j]); spec = dgp.make_spec("binormal_gauss", 0.70, d, 0.84)
        rel = {lab: 0 for lab in ALPHAS}; done = 0
        while done < M_ALT:
            b = min(2000, M_ALT - done)
            pc, nc, p0, n0 = dgp.simulate_site(rng, b, 32, 76, spec)
            r = core.delong_paired(pc, nc, p0, n0)
            pr = core.ni_pvalue(r["delta"], r["se_delta"], MARGIN)[0]
            rho_hat = core.within_class_rho(pc, nc, p0, n0)[0]
            inside = calib.inside_envelope(r["auc_0"], rho_hat)
            pcal = np.array([tab.plugin(np.array([pr[i]]), r["auc_0"][i], rho_hat[i], upper=True)[0] for i in range(b)])
            for lab, a in ALPHAS.items():
                rel[lab] += int(np.sum(inside & (pcal <= a)))
            done += b
        out[dlab] = {lab: v / M_ALT for lab, v in rel.items()}
    return out


def needed(rows, dlab, alab, target=0.8):
    xs = [(r["n_pos"], r["release"][dlab][alab]) for r in rows]
    for (n1, p1), (n2, p2) in zip(xs, xs[1:]):
        if p1 < target <= p2:
            return float(np.exp(np.log(n1) + (target - p1) / (p2 - p1) * (np.log(n2) - np.log(n1))))
    return None if xs[-1][1] < target else float(xs[0][0])


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); t0 = time.time()
    jobs = [(k, prof, n) for k, prof in enumerate(PROFILES) for n in NPOS]
    jobs.sort(key=lambda j: -j[2])
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as pool:
        cells = pool.map(cell, jobs, chunksize=1)
    by = {}
    for c in sorted(cells, key=lambda c: (c["profile"], c["n_pos"])):
        by.setdefault(c["profile"], []).append(c)
    summary = {p: {f"{dl} | alpha {al}": needed(rows, dl, al) for dl in DELTAS for al in ALPHAS} for p, rows in by.items()}
    chk = plugin_check()
    oracle = next(c for c in by["RUMC"] if c["n_pos"] == 30)  # nearest grid design; exact 32/76 computed below
    exact = cell((0, PROFILES[0], 32))
    res = {"protocol": "16_CLINICAL_AI_SPRINT/research/PROTOCOL_SITE_EVIDENCE_PROFILES.md", "seed": SEED, "M_null": M_NULL, "M_alt": M_ALT,
           "profiles": PROFILES, "cells": by, "events_needed_80pct": summary,
           "plugin_check_RUMC_32x76": {"plugin_procedure": chk, "oracle": exact["release"], "oracle_ratio_uncalibrated": exact["ratio_uncalibrated"]},
           "seconds": time.time() - t0}
    json.dump(res, open(os.path.join(OUT, "site_evidence_profiles.json"), "w"), indent=1)
    print(json.dumps(summary, indent=1)); print(json.dumps(res["plugin_check_RUMC_32x76"], indent=1)); print(f"{time.time() - t0:.0f}s")
