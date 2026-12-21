"""Analysis of the E7 post-review experiments (protocol PU01-R1-E7 v1.0): CSV summaries, criteria V and F, the A2 check,
replay verification, and the Supplement S14 tables.

Usage: python3 -I analyze_e7.py            (reads the folders next to this script; E7_OUT overrides, for development only)
"""
import glob, json, os, sys
import numpy as np
import pandas as pd

from sitecal import paths as P  # noqa: E402
HERE = os.environ.get("E7_OUT", P.legacy("12_E7_POST_REVIEW"))
from sitecal import core  # noqa: E402

LEV = [0.05 / j for j in range(1, 11)]
TEX = P.legacy("02_SUPPLEMENTARY_MATERIAL", "sections", "s14_tables_generated.tex")
OUTC = os.path.join(HERE, "summary")
os.makedirs(OUTC, exist_ok=True)


def load(d):
    return [json.load(open(f)) for f in sorted(glob.glob(os.path.join(HERE, d, "*.json")))]


def wlo(k, n):
    return float(core.wilson(k, n)[0])


def ratio(c, M, lev):
    return [c[i] / (M * l) for i, l in enumerate(lev)]


def crit_v(counts, M, lev=LEV):
    """Criterion V: fails if at some level the ratio exceeds 1.2 and the Wilson lower bound exceeds the level."""
    return not any(counts[i] / (M * l) > 1.2 and wlo(counts[i], M) > l for i, l in enumerate(lev))


# ----------------------------------------------------------------------------- component cells
def component(d):
    rows = []
    for z in load(d):
        if "kind" not in z:                                          # e.g. e7_1_table_diagnostics.json
            continue
        if "infeasible" in z:
            rows.append({"cell": z["id"], "mech": z["mech"], "design": f"{z['n_pos']}x{z['n_neg']}", "infeasible": True})
            continue
        M = z["M"]
        r = {"cell": z["id"], "mech": z["mech"], "design": f"{z['n_pos']}x{z['n_neg']}", "a0": z.get("a0"), "rho": z.get("rho"),
             "gap": z.get("gap"), "tau": z.get("tau"), "M": M, "infeasible": False}
        if "inside_rate" in z:
            r["abstention"] = 1 - z["inside_rate"]
            for k in ("p_raw", "p_cal", "p_bb", "p_plug", "p_env"):
                c = z["counts"][k][:10]
                rr = ratio(c, M, LEV)
                r[f"{k}_r025"], r[f"{k}_r005"], r[f"{k}_rmax"] = rr[1], rr[9], max(rr)
                r[f"{k}_V"] = crit_v(c, M)
            n_in = z["inside_n"]
            for k in ("p_cal", "p_bb"):
                c = z["counts_inside"][k]
                r[f"{k}_cond_rmax"] = max(c[i] / (n_in * l) for i, l in enumerate(LEV)) if n_in else np.nan
                r[f"{k}_cond_V"] = crit_v(c, n_in) if n_in else True          # criterion V among tested replicates
                r[f"{k}_joint_rmax"] = max(c[i] / (M * l) for i, l in enumerate(LEV))  # tested and rejected, over all replicates
            r["rho_hat_mean"] = z["rho_hat_mean"]
            if isinstance(z.get("coverage"), dict):
                for k in ("joint", "a0", "rho"):
                    r[f"cov_{k}"] = z["coverage"][k]
                    r[f"cov_{k}_hi"] = z["coverage_wilson"][k][1]
        else:                                                        # absolute-adequacy cells
            for k in ("p_abs_raw", "p_abs_cal"):
                c = z["counts"][k][:10]
                rr = ratio(c, M, LEV)
                r[f"{k}_r025"], r[f"{k}_r005"], r[f"{k}_rmax"] = rr[1], rr[9], max(rr)
                r[f"{k}_V"] = crit_v(c, M)
                c025 = z["counts"][k][1]
                r[f"{k}_V025"] = crit_v([c025], M, [0.025])
        rows.append(r)
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- family cells
POL = ["P1_local", "P2_bonf", "P3_holm", "P4_holm_025", "P2c_bonf_cal", "P5_cal_holm", "P5m_cal_holm_abstain_in_m", "P5s_bb_holm",
       "P6_cal_holm_abs"]


def family(d):
    rows = []
    for z in load(d):
        M = z["M"]
        for p, v in z["policies"].items():
            r = {"cell": z["id"], "mech": z["mech"], "design": z["design"], "K": z["K"], "config": z["config"], "a0": z["a0"], "rho": z["rho"],
                 "policy": p, "M": M, "fwer": v["fwer"], "fwer_joint": v["fwer_joint"], "power_joint": v["release_rate_joint_true_sites"]}
            r["fwer_lo"] = v["fwer_wilson"][0] if v["fwer_wilson"] else np.nan
            r["fwer_joint_lo"] = v["fwer_joint_wilson"][0]
            r["F_ok"] = not (r["fwer_lo"] > 0.05)
            r["F_joint_ok"] = not (r["fwer_joint_lo"] > 0.05)
            a2 = z.get("A2_P5_inferior_minus_boundary")
            if a2 and p == "P5_cal_holm":
                r["A2_diff"], r["A2_se"] = a2["mean"], a2["se"]
                r["A2_contradicted"] = a2["mean"] > 2 * a2["se"]
            rows.append(r)
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- scenarios and replays
def scenarios(d):
    rows = []
    for z in load(d):
        if "P5m_metrics" not in z:                                   # e.g. frontier_bootstrap.json
            continue
        mets = z.get("metrics_all") or z["metrics"]
        mets = {**mets, "P5m_cal_holm_abstain_in_m": z["P5m_metrics"]}
        for p, m in mets.items():
            pr = z["paired_vs_P5_ext"].get(p, {})
            jf = z["joint_claim_fwer"].get(p, {"fwer": np.nan, "wilson": [np.nan, np.nan]})
            rows.append({"scenario": z["name"], "policy": p, "M": z["M"], "FWER": m["FWER"], "FWER_lo": wlo(round(m["FWER"] * z["M"]), z["M"]),
                         "beneficial": m["E_beneficial_releases"], "erroneous": m["E_erroneous_releases"], "neutral": m["E_neutral_releases"],
                         "missed": m["E_missed_beneficial"], "inadequate": m.get("E_inadequate_releases", np.nan), "adoption": m["adoption_fraction"],
                         "joint_fwer": jf["fwer"], "joint_fwer_lo": jf["wilson"][0],
                         **{f"P5_minus_{k}": v[0] for k, v in pr.items()}, **{f"se_{k}": v[1] for k, v in pr.items()},
                         "verified": z.get("verified")})
    return pd.DataFrame(rows)


def replay_e3():
    rows = []
    for z in load("e7_7_replay_e3"):
        r = {"cell": z["id"], "K": z["K"], "design": f"{z['n_pos']}x{z['n_neg']}", "config": z["config"], "verified": z["verified"],
             "max_abs_diff": max(z["max_abs_diff"].values())}
        for k, v in z["paired"].items():
            r[f"{k}_mean"], r[f"{k}_se"] = v["mean"], v["se"]
        r.update({f"power_{k}": v for k, v in z["power"].items() if k in ("P5_cal_holm", "P4_holm_025", "P2c_bonf_cal", "P5s_bb_holm")})
        rows.append(r)
    df = pd.DataFrame(rows)
    summ = {}
    for k in ("P5_cal_holm-P4_holm_025", "P5_cal_holm-P2c_bonf_cal", "P5s_bb_holm-P4_holm_025"):
        ok = df[df.verified]
        summ[k] = {"mean": float(ok[f"{k}_mean"].mean()), "se": float(np.sqrt((ok[f"{k}_se"] ** 2).sum()) / len(ok)), "n_cells": int(len(ok)),
                   "min": float(ok[f"{k}_mean"].min()), "max": float(ok[f"{k}_mean"].max())}
    return df, summ


def fmt(x, nd=3):
    return "--" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.{nd}f}"


if __name__ == "__main__":
    out = {}
    tabs = {}
    for d in ("e7_1_box", "e7_2a_abs", "e7_3a_corner", "e7_4a_classdep"):
        if os.path.isdir(os.path.join(HERE, d)):
            tabs[d] = component(d); tabs[d].to_csv(os.path.join(OUTC, f"{d}.csv"), index=False)
    for d in ("e7_2b_joint", "e7_3b_family", "e7_4b_family"):
        if os.path.isdir(os.path.join(HERE, d)):
            tabs[d] = family(d); tabs[d].to_csv(os.path.join(OUTC, f"{d}.csv"), index=False)
    for d in ("e7_5_scenarios", "e7_6_replay_e4"):
        if os.path.isdir(os.path.join(HERE, d)):
            tabs[d] = scenarios(d); tabs[d].to_csv(os.path.join(OUTC, f"{d}.csv"), index=False)
    if os.path.isdir(os.path.join(HERE, "e7_7_replay_e3")):
        tabs["e7_7"], out["E7.7"] = replay_e3(); tabs["e7_7"].to_csv(os.path.join(OUTC, "e7_7_replay_e3.csv"), index=False)
    print({k: len(v) for k, v in tabs.items()})
    json.dump(out, open(os.path.join(OUTC, "e7_summary_partial.json"), "w"), indent=1, default=float)
