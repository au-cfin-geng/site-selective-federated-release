"""
Final matched-threshold A1/B1 policy comparison reported in the manuscript.

A1: every participating site must be inference-eligible and each site's
one-sided paired-DeLong non-inferiority p-value must satisfy
p_k <= alpha_eff=0.025. No Holm adjustment is used because the operational
decision is one conjunction; any R_N/R_U site or failed component test
forces federation-wide retention. No global gate is used.

B1: the same evidence gate is applied; R_N/R_U sites retain and are
excluded from the approval family. Holm step-down is applied across
eligible-site p-values at family operating level alpha_eff=0.025, and
rejected sites adopt. No global gate is used.

The simulation uses a Gaussian-copula paired-score model, deterministic
random seeds, and the complete eight-scenario stress-test set documented
in FINAL_POLICY_COMPARISON_PROTOCOL.md.
"""
import json
import os
import time
import numpy as np
from scipy import stats

OUT = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUT, exist_ok=True)

ALPHA_EFF = 0.025          # final calibrated component/family operating level (locked)
DELTA_SITE = 0.05
M_TRIALS = 20_000          # locked minimum per protocol
RNG_SEED = 820001          # documented, deterministic


def auc_to_mu_gap(auc):
    return np.sqrt(2) * stats.norm.ppf(auc)


def simulate_site(rng, n_pos, n_neg, auc_cand, auc_inc, rho):
    gap_cand, gap_inc = auc_to_mu_gap(auc_cand), auc_to_mu_gap(auc_inc)
    cov = np.array([[1.0, rho], [rho, 1.0]])
    L = np.linalg.cholesky(cov)

    def draw(n, mu_cand, mu_inc):
        z = rng.standard_normal((n, 2)) @ L.T
        return mu_cand + z[:, 0], mu_inc + z[:, 1]

    cp, ip = draw(n_pos, gap_cand / 2, gap_inc / 2)
    cn, iN = draw(n_neg, -gap_cand / 2, -gap_inc / 2)
    return cp, cn, ip, iN


def _rank_auc(pos, neg):
    n_pos, n_neg = len(pos), len(neg)
    if n_pos == 0 or n_neg == 0:
        return np.nan
    combined = np.concatenate([pos, neg])
    order = np.argsort(combined, kind="mergesort")
    ranks = np.empty(len(combined))
    ranks[order] = np.arange(1, len(combined) + 1)
    sorted_vals = combined[order]
    i = 0
    while i < len(sorted_vals):
        j = i
        while j < len(sorted_vals) and sorted_vals[j] == sorted_vals[i]:
            j += 1
        if j - i > 1:
            ranks[order[i:j]] = ranks[order[i:j]].mean()
        i = j
    rank_sum_pos = ranks[:n_pos].sum()
    return (rank_sum_pos - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)


def _psi_components(pos, neg):
    diff = pos[:, None] - neg[None, :]
    psi = (diff > 0).astype(float) + 0.5 * (diff == 0).astype(float)
    return psi.mean(axis=1), psi.mean(axis=0)


def delong_delta_se(pos_c, neg_c, pos_i, neg_i):
    n_pos, n_neg = len(pos_c), len(neg_c)
    if n_pos == 0 or n_neg == 0:
        return np.nan, np.nan
    auc_c, auc_i = _rank_auc(pos_c, neg_c), _rank_auc(pos_i, neg_i)
    v10_c, v01_c = _psi_components(pos_c, neg_c)
    v10_i, v01_i = _psi_components(pos_i, neg_i)

    def cov(a, b):
        return np.cov(a, b, ddof=1)[0, 1] if len(a) > 1 else 0.0

    var_c = cov(v10_c, v10_c) / n_pos + cov(v01_c, v01_c) / n_neg
    var_i = cov(v10_i, v10_i) / n_pos + cov(v01_i, v01_i) / n_neg
    cov_ci = cov(v10_c, v10_i) / n_pos + cov(v01_c, v01_i) / n_neg
    var_delta = max(var_c + var_i - 2 * cov_ci, 1e-12)
    return auc_c - auc_i, np.sqrt(var_delta)


def eligibility(n_pos, n_neg):
    if n_pos == 0 or n_neg == 0:
        return "STRUCTURALLY_NON_ESTIMABLE"
    if n_pos >= 15 and (n_neg / n_pos) <= 6:
        return "INFERENCE_ELIGIBLE"
    return "INFERENCE_UNVALIDATED"


def holm_reject(pvals, alpha):
    K = len(pvals)
    order = np.argsort(pvals)
    rejected = np.zeros(K, dtype=bool)
    for rank, idx in enumerate(order):
        thresh = alpha / (K - rank)
        if pvals[idx] <= thresh:
            rejected[idx] = True
        else:
            break
    return rejected


def wilson_ci(k, n, conf=0.95):
    if n == 0:
        return (float("nan"), float("nan"))
    z = stats.norm.ppf(1 - (1 - conf) / 2)
    phat = k / n
    denom = 1 + z**2 / n
    center = (phat + z**2 / (2 * n)) / denom
    half = (z * np.sqrt(phat * (1 - phat) / n + z**2 / (4 * n**2))) / denom
    return max(0.0, center - half), min(1.0, center + half)


def run_trial(K, n_pos_list, n_neg_list, auc_cand, auc_inc, rho, elig, rng):
    deltas, ses = np.full(K, np.nan), np.full(K, np.nan)
    pvals = np.full(K, 1.0)
    for k in range(K):
        if elig[k] != "INFERENCE_ELIGIBLE":
            continue
        cp, cn, ip, iN = simulate_site(rng, n_pos_list[k], n_neg_list[k], auc_cand[k], auc_inc[k], rho)
        d, se = delong_delta_se(cp, cn, ip, iN)
        deltas[k], ses[k] = d, se
        pvals[k] = 1 - stats.norm.cdf((d + DELTA_SITE) / se) if se > 0 else 1.0

    elig_idx = np.array([k for k in range(K) if elig[k] == "INFERENCE_ELIGIBLE"])
    all_elig = len(elig_idx) == K

    # A1: no Holm; every eligible site's own p <= alpha_eff; ANY non-eligible site -> zero
    if all_elig and len(elig_idx) > 0:
        site_pass = pvals[elig_idx] <= ALPHA_EFF
        a1_all_pass = bool(site_pass.all())
    else:
        a1_all_pass = False
    a1_approved = np.zeros(K, dtype=bool)
    if a1_all_pass:
        a1_approved[elig_idx] = True

    # B1: Holm across eligible sites only
    b1_approved = np.zeros(K, dtype=bool)
    if len(elig_idx) > 0:
        rej = holm_reject(pvals[elig_idx], ALPHA_EFF)
        b1_approved[elig_idx] = rej

    return {"A1": a1_approved, "B1": b1_approved}, deltas


def run_scenario(cfg, rng, M=M_TRIALS):
    K = cfg["K"]
    n_pos_list, n_neg_list = cfg["n_pos_list"], cfg["n_neg_list"]
    auc_cand, auc_inc = cfg["auc_cand"], cfg["auc_inc"]
    rho = cfg["rho"]

    elig = [eligibility(n_pos_list[k], n_neg_list[k]) for k in range(K)]
    true_delta = np.array(auc_cand) - np.array(auc_inc)
    true_unacceptable = np.array([
        (true_delta[k] <= -DELTA_SITE) and elig[k] == "INFERENCE_ELIGIBLE"
        for k in range(K)
    ])

    methods = ["A1", "B1"]
    fwer_violation = {m: 0 for m in methods}
    all_site_count = {m: 0 for m in methods}
    adoption_vals = {m: np.empty(M) for m in methods}

    for t in range(M):
        outcomes, deltas = run_trial(K, n_pos_list, n_neg_list, auc_cand, auc_inc, rho, elig, rng)
        for m in methods:
            approved = outcomes[m]
            if (approved & true_unacceptable).any():
                fwer_violation[m] += 1
            adoption_vals[m][t] = approved.sum() / K
            if approved.all() and K > 0:
                all_site_count[m] += 1

    result = {
        "scenario": cfg["name"], "K": K,
        "n_pos": n_pos_list, "n_neg": n_neg_list,
        "eligibility_vector": elig,
        "true_delta_site": [round(float(d), 4) for d in true_delta],
        "true_unacceptable_sites": [int(k) for k in np.where(true_unacceptable)[0]],
        "M_trials": M,
    }
    z = stats.norm.ppf(0.975)
    for m in methods:
        fwer_hat = fwer_violation[m] / M
        allsite_hat = all_site_count[m] / M
        adopt_mean = float(adoption_vals[m].mean())
        adopt_se = float(adoption_vals[m].std(ddof=1) / np.sqrt(M))
        result[m] = {
            "site_adoption_fraction": round(adopt_mean, 4),
            "site_adoption_fraction_mc_ci95": [round(max(0, adopt_mean - z * adopt_se), 4),
                                                round(min(1, adopt_mean + z * adopt_se), 4)],
            "fwer_false_approval": round(fwer_hat, 4),
            "fwer_wilson95": [round(x, 4) for x in wilson_ci(fwer_violation[m], M)],
            "all_site_adoption_probability": round(allsite_hat, 4),
            "all_site_adoption_wilson95": [round(x, 4) for x in wilson_ci(all_site_count[m], M)],
        }
    result["absolute_diff_pp_B1_minus_A1"] = round(
        (result["B1"]["site_adoption_fraction"] - result["A1"]["site_adoption_fraction"]) * 100, 2
    )
    return result


def build_scenarios():
    """EXACT reuse of structural_ablation_2x2.py's build_scenarios() --
    the complete, prespecified 8-scenario set, no subset."""
    base_auc = 0.75
    rho = 0.6
    scenarios = []

    for K, npos in [(3, 15), (5, 15), (10, 15), (3, 30), (3, 50)]:
        scenarios.append(dict(name=f"all_acceptable_K{K}_npos{npos}", K=K,
                               n_pos_list=[npos] * K, n_neg_list=[3 * npos] * K,
                               auc_cand=[base_auc] * K, auc_inc=[base_auc] * K,
                               rho=rho))

    scenarios.append(dict(name="one_lowvol_unacceptable_K3", K=3,
                           n_pos_list=[5, 40, 40], n_neg_list=[15, 120, 120],
                           auc_cand=[base_auc - 0.12, base_auc, base_auc], auc_inc=[base_auc] * 3,
                           rho=rho))

    scenarios.append(dict(name="several_unacceptable_K5", K=5,
                           n_pos_list=[15, 15, 15, 40, 40], n_neg_list=[45, 45, 45, 120, 120],
                           auc_cand=[base_auc - 0.08, base_auc - 0.09, base_auc - 0.10, base_auc, base_auc],
                           auc_inc=[base_auc] * 5,
                           rho=rho))

    n_pos_10 = [5, 10, 15, 20, 25, 30, 35, 40, 45, 50]
    deltas_10 = [-0.10, -0.02, 0.0, 0.02, 0.04, 0.06, -0.03, 0.01, 0.05, -0.06]
    scenarios.append(dict(name="mixed_benefits_K10", K=10,
                           n_pos_list=n_pos_10, n_neg_list=[3 * n for n in n_pos_10],
                           auc_cand=[base_auc + d for d in deltas_10], auc_inc=[base_auc] * 10,
                           rho=rho))

    assert len(scenarios) == 8, f"expected exactly 8 prespecified scenarios, got {len(scenarios)}"
    return scenarios


def main():
    t0 = time.time()
    rng = np.random.default_rng(RNG_SEED)
    all_results = []
    for cfg in build_scenarios():
        t1 = time.time()
        res = run_scenario(cfg, rng)
        dt = time.time() - t1
        print(f"[{dt:.1f}s] {cfg['name']}: elig={res['eligibility_vector']} "
              f"A1={res['A1']['site_adoption_fraction']} B1={res['B1']['site_adoption_fraction']} "
              f"diff_pp={res['absolute_diff_pp_B1_minus_A1']} "
              f"A1_fwer={res['A1']['fwer_false_approval']} B1_fwer={res['B1']['fwer_false_approval']}")
        all_results.append(res)

    json_path = os.path.join(OUT, "final_policy_comparison_results.json")
    with open(json_path, "w") as f:
        json.dump(all_results, f, indent=2)

    # flat CSV for easy review
    import csv
    csv_path = os.path.join(OUT, "final_policy_comparison_results.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["scenario", "K", "eligibility_vector",
                    "A1_adoption_frac", "A1_adoption_ci95", "B1_adoption_frac", "B1_adoption_ci95",
                    "diff_pp_B1_minus_A1",
                    "A1_all_site_prob", "A1_all_site_wilson95", "B1_all_site_prob", "B1_all_site_wilson95",
                    "A1_fwer", "A1_fwer_wilson95", "B1_fwer", "B1_fwer_wilson95", "M_trials"])
        for r in all_results:
            w.writerow([r["scenario"], r["K"], r["eligibility_vector"],
                        r["A1"]["site_adoption_fraction"], r["A1"]["site_adoption_fraction_mc_ci95"],
                        r["B1"]["site_adoption_fraction"], r["B1"]["site_adoption_fraction_mc_ci95"],
                        r["absolute_diff_pp_B1_minus_A1"],
                        r["A1"]["all_site_adoption_probability"], r["A1"]["all_site_adoption_wilson95"],
                        r["B1"]["all_site_adoption_probability"], r["B1"]["all_site_adoption_wilson95"],
                        r["A1"]["fwer_false_approval"], r["A1"]["fwer_wilson95"],
                        r["B1"]["fwer_false_approval"], r["B1"]["fwer_wilson95"], r["M_trials"]])

    print(f"\nTotal time: {time.time()-t0:.1f}s. Written: {json_path}, {csv_path}")


if __name__ == "__main__":
    main()
