"""E4 (protocol §6): decision-quality policy benchmark on shared draws. Seed root 20261105; M = 10,000 per scenario."""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np
from sitecal import calib, federation, policies
from sitecal import paths as P
OUT = P.outdir("05_POLICY_BENCHMARK", "e4_scenarios")
SEED, M, CHUNK, TAU = 20261105, 10000, 2000, 0.70
ALPHAS = [0.005, 0.01, 0.025, 0.05, 0.10]
STORE = None


def S(name, n_pos, n_neg, a0, deltas, rho, mech="binormal_gauss", margin=0.05, family="original"):
    K = len(deltas)
    rep = lambda v: list(v) if isinstance(v, (list, tuple)) else [v] * K
    return {"name": name, "family": family, "n_pos": rep(n_pos), "n_neg": rep(n_neg), "a0": rep(a0), "delta": list(deltas),
            "rho": rep(rho), "mech": mech, "margin": margin}


def scenarios():
    sc = []
    for K, npos in [(3, 15), (5, 15), (10, 15), (3, 30), (3, 50)]:
        sc.append(S(f"S_all_acceptable_K{K}_npos{npos}", npos, 3 * npos, 0.75, [0.0] * K, 0.6))
    sc.append(S("S_one_lowvol_unacceptable_K3", [5, 40, 40], [15, 120, 120], 0.75, [-0.12, 0, 0], 0.6))
    sc.append(S("S_several_unacceptable_K5", [15, 15, 15, 40, 40], [45, 45, 45, 120, 120], 0.75, [-0.08, -0.09, -0.10, 0, 0], 0.6))
    n10 = [5, 10, 15, 20, 25, 30, 35, 40, 45, 50]
    sc.append(S("S_mixed_benefits_K10", n10, [3 * n for n in n10], 0.75, [-0.10, -0.02, 0, 0.02, 0.04, 0.06, -0.03, 0.01, 0.05, -0.06], 0.6))
    new = []
    new.append(S("D1_benefit_harm_mix", 25, 75, 0.75, [0.06, 0.04, 0.0, -0.03, -0.06, -0.10], 0.8, family="new"))
    new.append(S("D2_noninferior_not_beneficial", 30, 90, 0.75, [-0.03, -0.02, -0.01, 0.0, 0.0], 0.8, family="new"))
    new.append(S("D3_poor_absolute_performance", [15, 17, 25, 30], [32, 76, 75, 90], [0.55, 0.80, 0.60, 0.85], [0.07, 0.02, 0.06, 0.01], 0.8, family="new"))
    new.append(S("D4_insufficient_evidence", [8, 12, 15, 30, 50], [24, 36, 45, 90, 150], 0.75, [0.03] * 5, 0.8, family="new"))
    d5n = [15, 20, 25, 30, 40, 50, 10, 12, 15, 20, 25, 30, 40, 50, 17]
    d5m = [45, 60, 75, 90, 120, 150, 30, 100, 45, 60, 75, 90, 120, 150, 76]
    d5d = [-0.08, -0.05, -0.02, 0, 0.02, 0.04, 0.06, -0.05, 0.03, -0.03, 0.05, 0, -0.06, 0.02, -0.05]
    new.append(S("D5_large_heterogeneous_K15", d5n, d5m, [[0.65, 0.75, 0.85][k % 3] for k in range(15)], d5d, 0.85, family="new"))
    new.append(S("D6_high_corr_high_auroc", 25, 75, 0.85, [-0.05] * 3 + [0.03] * 4, 0.95, family="new"))
    new.append(S("D7_varying_auroc", 30, 90, [0.60, 0.70, 0.80, 0.90], [0.04, 0.02, 0.0, -0.02], 0.8, family="new"))
    for i, (dr, dp) in enumerate([(-0.05, -0.05), (0.0, 0.0), (0.02, 0.07), (-0.08, 0.07), (0.02, -0.08)]):
        new.append(S(f"D8_picai_like_{i+1}", [17, 15, 0], [76, 32, 37], [0.79, 0.55, 0.75], [dr, dp, 0.0], 0.9, family="new"))
    for i, (dc, dh) in enumerate([(-0.05, -0.05), (0.0, 0.0), (0.05, 0.05), (0.05, -0.08)]):
        new.append(S(f"D9_heart_like_{i+1}", [48, 33, 15, 35], [56, 56, 1, 10], 0.80, [dc, dh, 0.03, 0.03], 0.8, family="new"))
    sc += new
    for mech in ("crossing_roc", "ties_round20"):
        for base in [x for x in new if x["name"] in ("D1_benefit_harm_mix", "D3_poor_absolute_performance", "D8_picai_like_3")]:
            sc.append({**base, "name": base["name"] + "__" + mech, "mech": mech, "family": "misspecified"})
    for dl in (0.02, 0.05, 0.08, 0.12):
        sc.append(S(f"MARGIN_all_acceptable_d{dl}", 15, 45, 0.75, [-dl + 0.03] * 3, 0.6, margin=dl, family="margin"))
        sc.append(S(f"MARGIN_all_boundary_d{dl}", 15, 45, 0.75, [-dl] * 3, 0.6, margin=dl, family="margin"))
        sc.append(S(f"MARGIN_one_unacceptable_d{dl}", 15, 45, 0.75, [-dl - 0.03, -dl + 0.03, -dl + 0.03], 0.6, margin=dl, family="margin"))
        sc.append(S(f"MARGIN_one_beneficial_d{dl}", 15, 45, 0.75, [0.05, -dl + 0.03, -dl + 0.03], 0.6, margin=dl, family="margin"))
    for i, s in enumerate(sc):
        s["seed"] = [SEED, i]
    return sc


def run(sc):
    global STORE
    if STORE is None:
        STORE = calib.TableStore(P.legacy("04_STATISTICAL_METHOD", "tables"))
    path = os.path.join(OUT, sc["name"] + ".json")
    if os.path.exists(path):
        return "skip"
    margin = sc["margin"]; K = len(sc["delta"])
    sites = [federation.site_spec(sc["n_pos"][k], sc["n_neg"][k], sc["mech"], sc["a0"][k], sc["delta"][k], sc["rho"][k], margin) for k in range(K)]
    taus = (TAU,) if margin == 0.05 else ()
    rng = np.random.default_rng(sc["seed"])
    rel_all, front, reasons = {}, {}, {}
    done, t0 = 0, time.time()
    while done < M:
        bsz = min(CHUNK, M - done)
        pol, stl, elig = federation.simulate(rng, sites, bsz, margin, STORE, taus=taus, tau=TAU)
        for k, v in pol.items():
            rel_all.setdefault(k, []).append(v)
        if margin == 0.05:
            for k, v in federation.frontier(stl, elig, ALPHAS).items():
                front.setdefault(k, []).append(v)
            rr = {"P5_cal_holm": policies.retention_reasons(stl, elig, pol["P5_cal_holm"])}
            if "P6_cal_holm_abs" in pol:
                rr["P6_cal_holm_abs"] = policies.retention_reasons(stl, elig, pol["P5_cal_holm"], pol["P6_cal_holm_abs"])
            for k, v in rr.items():
                reasons[k] = reasons.get(k, 0) + v * bsz
        done += bsz
    delta = np.array(sc["delta"]); auc_c = np.array([s["auc_c"] for s in sites])
    res = {**sc, "M": M, "eligibility": [policies.screen(a, b) for a, b in zip(sc["n_pos"], sc["n_neg"])], "auc_c": auc_c.tolist(), "metrics": {}, "paired_vs_P5": {}}
    R = {k: np.vstack(v) for k, v in rel_all.items()}
    for k, rel in R.items():
        res["metrics"][k] = policies.metrics(rel, delta, margin, auc_c=auc_c, tau=TAU)
        res["metrics"][k]["site_release_rate"] = rel.mean(axis=0).tolist()
    U = delta <= -margin + 1e-12; Bn = delta > 1e-12
    if "P5_cal_holm" in R:
        r5 = R["P5_cal_holm"]
        for k, rel in R.items():
            dif_b = r5[:, Bn].sum(1) - rel[:, Bn].sum(1); dif_e = r5[:, U].sum(1) - rel[:, U].sum(1); dif_c = r5[:, ~U].sum(1) - rel[:, ~U].sum(1)
            res["paired_vs_P5"][k] = {"d_beneficial": [float(dif_b.mean()), float(dif_b.std(ddof=1) / np.sqrt(M))],
                                      "d_erroneous": [float(dif_e.mean()), float(dif_e.std(ddof=1) / np.sqrt(M))],
                                      "d_correct": [float(dif_c.mean()), float(dif_c.std(ddof=1) / np.sqrt(M))]}
    if front:
        res["frontier"] = {}
        for (k, a), v in front.items():
            rel = np.vstack(v)
            res["frontier"][f"{k}@{a}"] = {"fwer": float(((rel & U[None, :]).any(1)).mean()),
                                            "beneficial_rate": float(rel[:, Bn].mean()) if Bn.any() else None,
                                            "E_erroneous": float(rel[:, U].sum(1).mean()), "E_beneficial": float(rel[:, Bn].sum(1).mean())}
    res["retention_reasons"] = {k: {"states": list(policies.STATES), "by_site": (v / M).tolist()} for k, v in reasons.items()}
    res["seconds"] = time.time() - t0
    json.dump(res, open(path, "w"), default=float)
    return f"{sc['name']} {time.time()-t0:.0f}s"


if __name__ == "__main__":
    sc = scenarios()
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 10) as pool:
        for i, msg in enumerate(pool.imap_unordered(run, sc)):
            print(time.strftime("%H:%M:%S"), i, msg, flush=True)
    print("E4 DONE", len(sc), "scenarios", flush=True)
