"""Aggregate the E4 decision-quality benchmark; write the CSV tables (Figure 3: make_fig3.py)."""
import glob, json, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sitecal import paths as P  # noqa: E402
HERE = P.legacy("05_POLICY_BENCHMARK")
FIG = P.legacy("01_REVISED_MANUSCRIPT", "figures")
POL = ["P0a_allsites_matched", "P0b_allsites_own", "P0c_allsites_cal", "PG_pooled", "P1_local", "P1c_local_cal", "P2_bonf", "P2c_bonf_cal",
       "P3_holm", "P4_holm_025", "P5_cal_holm", "P5s_bb_holm", "P5p_plugin_hat", "P5e_envelope", "P5t_t_ref", "P6_cal_holm_abs"]
SHORT = {"P0a_allsites_matched": "All sites (0.025)", "P0b_allsites_own": "All sites (0.05)", "P0c_allsites_cal": "All sites (calibrated)",
         "PG_pooled": "Pooled gate", "P1_local": "Local NI", "P1c_local_cal": "Local NI (calibrated)", "P2_bonf": "Bonferroni",
         "P2c_bonf_cal": "Bonferroni (calibrated)", "P3_holm": "Holm 0.05", "P4_holm_025": "Original (Holm 0.025)",
         "P5_cal_holm": "Calibrated Holm", "P5s_bb_holm": "Strict calibrated", "P5p_plugin_hat": "Plug-in (no MC bound)",
         "P5e_envelope": "Envelope", "P5t_t_ref": "t reference", "P6_cal_holm_abs": "Calibrated joint (tau=0.70)"}


def load():
    out = []
    for f in sorted(glob.glob(os.path.join(HERE, "e4_scenarios", "*.json"))):
        out.append(json.load(open(f)))
    return out


def main():
    sc = load()
    rows = []
    for s in sc:
        for p, m in s["metrics"].items():
            r = {"scenario": s["name"], "family": s["family"], "K": len(s["delta"]), "policy": p, "label": SHORT.get(p, p)}
            r.update({k: v for k, v in m.items() if k != "site_release_rate"})
            if p in s.get("paired_vs_P5", {}):
                d = s["paired_vs_P5"][p]
                r["P5_minus_policy_beneficial"], r["se_beneficial"] = d["d_beneficial"]
                r["P5_minus_policy_erroneous"], r["se_erroneous"] = d["d_erroneous"]
            rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(HERE, "e4_metrics_long.csv"), index=False)
    key = ["E_beneficial_releases", "E_neutral_releases", "E_erroneous_releases", "FWER", "E_missed_beneficial", "adoption_fraction"]
    main_pols = ["P0b_allsites_own", "PG_pooled", "P1_local", "P2_bonf", "P3_holm", "P4_holm_025", "P5_cal_holm", "P5s_bb_holm", "P6_cal_holm_abs"]
    wide = df[df.policy.isin(main_pols)].pivot_table(index=["family", "scenario"], columns="label", values=key)
    wide.to_csv(os.path.join(HERE, "e4_metrics_wide.csv"))
    # frontier: worst-case FWER over S + D scenarios vs mean beneficial-release rate over scenarios with beneficial sites
    fr = []
    base = [s for s in sc if s["family"] in ("original", "new") and "frontier" in s]
    for key_ in base[0]["frontier"].keys():
        pol, a = key_.split("@")
        fw = [s["frontier"][key_]["fwer"] for s in base]
        br = [s["frontier"][key_]["beneficial_rate"] for s in base if s["frontier"][key_]["beneficial_rate"] is not None]
        fr.append({"policy": pol, "alpha": float(a), "worst_fwer": max(fw), "mean_beneficial_rate": float(np.mean(br)),
                   "worst_scenario": base[int(np.argmax(fw))]["name"]})
    fr = pd.DataFrame(fr).sort_values(["policy", "alpha"])
    fr.to_csv(os.path.join(HERE, "e4_frontier.csv"), index=False)
    # retention reasons for the calibrated rule (aggregated over sites/scenarios)
    rr = []
    for s in sc:
        for p, v in s.get("retention_reasons", {}).items():
            for k, row in enumerate(v["by_site"]):
                rr.append({"scenario": s["name"], "policy": p, "site": k, **dict(zip(v["states"], row))})
    pd.DataFrame(rr).to_csv(os.path.join(HERE, "e4_retention_reasons.csv"), index=False)
    # Figure 3 is drawn by make_fig3.py (it adds the post-review E7.6 frontier).
    print(fr.to_string())
    return df, fr


if __name__ == "__main__":
    main()
