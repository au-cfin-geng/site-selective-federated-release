"""Exploratory decomposition of the uncalibrated paired DeLong test's tail error.

Protocol (written before the run): 18_FINAL_WRITING_POLISH/protocols/PROTOCOL_TAIL_MECHANISM.md
Binormal calibration model only; candidate at the margin; no patient-level data; no new test or correction.
Usage: python3 -I run_tail_mechanism.py <workers>
"""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np
from scipy import stats
from scipy.special import ndtri
HERE = os.path.dirname(os.path.abspath(__file__)); METHOD = os.path.dirname(HERE); ROOT = os.path.dirname(METHOD)
from sitecal import core, dgp  # noqa: E402
from sitecal import paths as P  # noqa: E402

SEED3, M, M_SD, CHUNK, MARGIN = 20261121, 400_000, 400_000, 4000, 0.05
LEVELS = {"0.05": 0.05, "0.005": 0.005}
PROFILES = [  # name, n_pos, n_neg, incumbent AUROC, correlation, published uncalibrated ratio at 0.005 (E2, 60,000 replicates)
    ("P1 accurate incumbent, close update", 17, 76, 0.88, 0.92, 5.143333),
    ("P2 accurate incumbent, less similar update", 17, 76, 0.88, 0.50, 1.960000),
    ("P3 less accurate incumbent, close update", 17, 76, 0.62, 0.92, 1.630000),
    ("P4 as P1 with more events", 50, 150, 0.88, 0.92, 2.496667)]
M_E2 = 60_000
OUT = P.legacy("18_FINAL_WRITING_POLISH", "results")


def draw(rng, n_pos, n_neg, a0, rho, B):
    spec = dgp.make_spec("binormal_gauss", a0, -MARGIN, rho)
    pc, nc, p0, n0 = dgp.simulate_site(rng, B, n_pos, n_neg, spec)
    r = core.delong_paired(pc, nc, p0, n0)
    _, v10c, v01c = core.placement_values(pc, nc)
    _, v100, v010 = core.placement_values(p0, n0)
    d10, d01 = v10c - v100, v01c - v010
    var_pos = core._rowcov(d10, d10) / n_pos
    var_neg = core._rowcov(d01, d01) / n_neg
    ok = r["se_delta"] ** 2 > 1e-10
    assert np.allclose((var_pos + var_neg)[ok], (r["se_delta"] ** 2)[ok], rtol=1e-9, atol=1e-14)
    return r["delta"], r["se_delta"], var_pos, var_neg


def collect(rng, n_pos, n_neg, a0, rho, total, keep_all):
    out = {"delta": [], "se": [], "var_pos": [], "var_neg": []}
    done = 0
    while done < total:
        b = min(CHUNK, total - done)
        d, se, vp, vn = draw(rng, n_pos, n_neg, a0, rho, b)
        out["delta"].append(d)
        if keep_all:
            out["se"].append(se); out["var_pos"].append(vp); out["var_neg"].append(vn)
        done += b
    return {k: np.concatenate(v) for k, v in out.items() if v}


def wilson(k, n):
    lo, hi = core.wilson(np.array([k]), np.array([n]))
    return float(lo[0]), float(hi[0])


def profile(job):
    k, (name, n_pos, n_neg, a0, rho, published) = job
    t0 = time.time()
    sd_stream = collect(np.random.default_rng([SEED3, k, n_pos, 1]), n_pos, n_neg, a0, rho, M_SD, keep_all=False)
    sd_true = float(np.std(sd_stream["delta"], ddof=1))
    main = collect(np.random.default_rng([SEED3, k, n_pos, 0]), n_pos, n_neg, a0, rho, M, keep_all=True)
    d, se = main["delta"], main["se"]
    var = se ** 2
    t_std, t_orc = (d + MARGIN) / se, (d + MARGIN) / sd_true
    res = {"name": name, "n_pos": n_pos, "n_neg": n_neg, "a0": a0, "rho": rho, "M": M, "M_sd": M_SD,
           "sd_true": sd_true, "mean_delta": float(d.mean()), "skewness_delta": float(stats.skew(d)),
           "excess_kurtosis_delta": float(stats.kurtosis(d)), "ratio": {}, "ratio_ci": {}}
    for lab, a in LEVELS.items():
        z = float(ndtri(1.0 - a))
        for stat, t in (("standard", t_std), ("oracle_sd", t_orc)):
            kk = int(np.sum(t > z)); lo, hi = wilson(kk, M)
            res["ratio"][f"{stat} {lab}"] = kk / M / a
            res["ratio_ci"][f"{stat} {lab}"] = [lo / a, hi / a]
    rel = se / sd_true
    res["se_over_sd"] = {"mean": float(rel.mean()), "q05": float(np.quantile(rel, 0.05)),
                         "q50": float(np.quantile(rel, 0.5)), "q95": float(np.quantile(rel, 0.95))}
    res["cv_se"] = float(se.std(ddof=1) / se.mean())
    res["nu_eff_variance"] = float(2.0 / (var.std(ddof=1) / var.mean()) ** 2)
    rej = t_std > float(ndtri(1.0 - 0.005))
    res["rejected_0.005"] = {"n": int(rej.sum()), "share_se_below_sd": float(np.mean(se[rej] < sd_true)),
                             "median_se_over_sd": float(np.median(rel[rej]))}
    res["spearman_delta_se"] = float(stats.spearmanr(d, se).statistic)
    res["share_variance_from_events"] = float(np.mean(main["var_pos"] / (main["var_pos"] + main["var_neg"])))
    # regression check against E2 (three combined Monte Carlo standard errors)
    a = 0.005
    r_new, r_pub = res["ratio"]["standard 0.005"], published
    se_comb = np.sqrt(r_new * a * (1 - r_new * a) / M + r_pub * a * (1 - r_pub * a) / M_E2) / a
    res["regression"] = {"published_E2": r_pub, "difference": r_new - r_pub, "three_se": float(3 * se_comb),
                         "pass": bool(abs(r_new - r_pub) <= 3 * se_comb)}
    res["seconds"] = time.time() - t0
    return res


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    with Pool(workers) as pool:
        results = pool.map(profile, list(enumerate(PROFILES)))
    rec = {"protocol": "18_FINAL_WRITING_POLISH/protocols/PROTOCOL_TAIL_MECHANISM.md", "seed_root": SEED3, "margin": MARGIN,
           "status": "exploratory, post hoc mechanism analysis within the binormal calibration model",
           "profiles": results, "regression_all_pass": all(r["regression"]["pass"] for r in results),
           "seconds": time.time() - t0}
    with open(os.path.join(OUT, "tail_mechanism.json"), "w") as f:
        json.dump(rec, f, indent=1)
    for r in results:
        print(f"{r['name']}: std {r['ratio']['standard 0.005']:.2f} (0.05: {r['ratio']['standard 0.05']:.2f}), "
              f"oracle {r['ratio']['oracle_sd 0.005']:.2f} (0.05: {r['ratio']['oracle_sd 0.05']:.2f}); SD* {r['sd_true']:.4f}; "
              f"CV(SE) {r['cv_se']:.3f}; nu_eff {r['nu_eff_variance']:.1f}; rejected: SE<SD* {r['rejected_0.005']['share_se_below_sd']:.2f}, "
              f"median SE/SD* {r['rejected_0.005']['median_se_over_sd']:.2f}; spearman {r['spearman_delta_se']:.2f}; "
              f"events share {r['share_variance_from_events']:.2f}; skew {r['skewness_delta']:.2f}; "
              f"regression {'pass' if r['regression']['pass'] else 'FAIL'} ({r['regression']['difference']:+.2f} vs 3SE {r['regression']['three_se']:.2f}); "
              f"{r['seconds']:.0f}s")
    print("regression all pass:", rec["regression_all_pass"])


if __name__ == "__main__":
    main()
