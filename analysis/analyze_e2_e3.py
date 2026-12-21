"""Aggregate E2 (component validity) and E3 (family-level FWER) results; write CSV summaries and figures."""
import glob, json, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sitecal import paths as P  # noqa: E402
HERE = P.legacy("06_ROBUSTNESS_VALIDATION")
from sitecal import core  # noqa: E402

FIG = P.legacy("01_REVISED_MANUSCRIPT", "figures")
os.makedirs(FIG, exist_ok=True)
LABEL = {"binormal_gauss": "Calibration family (off-grid)", "monotone_logistic": "Monotone transform (check)",
         "uneq_var_b0.6": "Unequal variance, b=0.6", "uneq_var_b1.5": "Unequal variance, b=1.5", "crossing_roc": "Crossing ROC curves",
         "class_rho_pos_low": "Lower dependence in positives", "class_rho_neg_low": "Lower dependence in negatives",
         "t3_copula": "Student-t3 copula", "clayton": "Clayton copula (lower tail)", "clayton_survival": "Clayton copula (upper tail)",
         "ties_round20": "Ties: 21-level rounding", "floor_mass0.4": "Ties: shared floor mass", "mixture_casemix": "Case-mix mixture",
         "bi_t3": "Heavy-tailed classes (bi-t3)", "plasmode_heart": "Empirical plasmode (heart data)"}


def e2():
    rows = []
    for f in glob.glob(os.path.join(HERE, "e2_cells", "*.json")):
        c = json.load(open(f))
        if "infeasible" in c:
            rows.append({"mech": c["mech"], "design": f"{c['n_pos']}x{c['n_neg']}", "a0": c["a0"], "rho": c["rho"], "infeasible": True})
            continue
        M = c["M"]
        rec = {"mech": c["mech"], "design": f"{c['n_pos']}x{c['n_neg']}", "a0": c["a0"] if c["a0"] is not None else round(c["spec_auc_0"], 3),
               "rho": c["rho"] if c["rho"] is not None else round(c["mean_rho_hat"], 3), "infeasible": False, "M": M,
               "inside_rate": c["inside_rate"], "mean_rho_hat": c["mean_rho_hat"], "mean_auc0_hat": c["mean_auc0_hat"]}
        lev, lraw = c["levels"], c["levels_raw"]
        for j, l in enumerate(lev):
            jj = j + 1
            for k in ("p_cal", "p_bb", "p_plug", "p_env", "p_t"):
                rec[f"{k}_infl_{jj}"] = c["counts"][k][j] / M / l
            rec[f"p_raw_infl_{jj}"] = c["counts"]["p_raw"][j] / M / l
            rec[f"p_raw025_infl_{jj}"] = c["counts"]["p_raw"][10 + j] / M / lraw[10 + j]
            # 95% Wilson lower bound of the calibrated size, relative to nominal
            lo, hi = core.wilson(c["counts"]["p_cal"][j], M)
            rec[f"p_cal_lo_{jj}"] = float(lo) / l
        # identity-based all-boundary Holm FWER for m sites (R_V treated as non-rejection; approximation)
        for m in range(2, 11):
            s_raw05 = c["counts"]["p_raw"][m - 1] / M
            s_raw025 = c["counts"]["p_raw"][10 + m - 1] / M
            s_cal = c["counts_inside"]["p_cal"][m - 1] / M
            rec[f"fwer_P3_m{m}"] = 1 - (1 - s_raw05) ** m
            rec[f"fwer_P4_m{m}"] = 1 - (1 - s_raw025) ** m
            rec[f"fwer_P5_m{m}"] = 1 - (1 - s_cal) ** m
        rows.append(rec)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(HERE, "e2_validity_cells.csv"), index=False)
    ok = df[~df.infeasible]
    summ = []
    for mech, g in ok.groupby("mech"):
        s = {"mechanism": LABEL.get(mech, mech), "cells": len(g)}
        for key, j in (("raw", 10), ("raw", 2), ("p_cal", 10), ("p_cal", 2), ("p_bb", 10), ("p_plug", 10), ("p_t", 10)):
            col = f"{key}_infl_{j}" if key != "raw" else f"p_raw_infl_{j}"
            s[f"{key}@0.05/{j}_median"] = g[col].median(); s[f"{key}@0.05/{j}_max"] = g[col].max()
        s["p_cal_cells_lo_gt1_at_m10"] = int((g["p_cal_lo_10"] > 1).sum())
        s["p_cal_cells_infl_gt1.2_at_m10"] = int((g["p_cal_infl_10"] > 1.2).sum())
        s["fwer_P4_m10_max"] = g["fwer_P4_m10"].max(); s["fwer_P5_m10_max"] = g["fwer_P5_m10"].max()
        s["fwer_P4_m5_max"] = g["fwer_P4_m5"].max(); s["fwer_P5_m5_max"] = g["fwer_P5_m5"].max()
        s["fwer_P4_m2_max"] = g["fwer_P4_m2"].max(); s["fwer_P5_m2_max"] = g["fwer_P5_m2"].max()
        s["abstention_mean"] = 1 - g["inside_rate"].mean()
        summ.append(s)
    sm = pd.DataFrame(summ)
    order = [LABEL[k] for k in LABEL if LABEL[k] in set(sm.mechanism)]
    sm["o"] = sm.mechanism.map({k: i for i, k in enumerate(order)}); sm = sm.sort_values("o").drop(columns="o")
    sm.to_csv(os.path.join(HERE, "e2_validity_summary.csv"), index=False)
    # Figure 2 is drawn from e2_validity_cells.csv by make_fig2.py (drawn at the manuscript text width).
    return sm


def e3():
    rows = []
    for f in glob.glob(os.path.join(HERE, "e3_cells", "*.json")):
        c = json.load(open(f))
        for pol, v in c["policies"].items():
            rows.append({"block": c["block"], "mech": c["mech"], "design": f"{c['n_pos']}x{c['n_neg']}", "K": c["K"], "config": c["config"],
                         "a0": c["a0"], "rho": c["rho"], "policy": pol, "fwer": v["fwer"], "fwer_lo": v["fwer_wilson"][0],
                         "fwer_hi": v["fwer_wilson"][1], "power": v["power"], "adoption": v["adoption"]})
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(HERE, "e3_family_cells.csv"), index=False)
    pols = ["P1_local", "P2_bonf", "P3_holm", "P4_holm_025", "P5_cal_holm", "P5s_bb_holm", "P5p_plugin_hat", "P5t_t_ref", "P5e_envelope"]
    summ = []
    for blk, g in df.groupby("block"):
        for p in pols:
            h = g[g.policy == p]
            if h.empty:
                continue
            pw = h.power.dropna()
            summ.append({"block": blk, "policy": p, "cells": len(h), "max_fwer": h.fwer.max(), "cells_point_gt_0.05": int((h.fwer > 0.05).sum()),
                         "cells_lo_gt_0.05": int((h.fwer_lo > 0.05).sum()), "mean_power": pw.mean() if len(pw) else np.nan,
                         "worst_cell": h.loc[h.fwer.idxmax(), ["mech", "design", "K", "config", "a0", "rho"]].to_dict()})
    sm = pd.DataFrame(summ)
    sm.to_csv(os.path.join(HERE, "e3_family_summary.csv"), index=False)
    # paired power comparison P5 vs P4 on the original grid (24 power cells)
    a = df[(df.block == "a_original_grid") & df.power.notna()]
    piv = a.pivot_table(index=["design", "K", "config"], columns="policy", values="power")
    if {"P5_cal_holm", "P4_holm_025"} <= set(piv.columns):
        d = piv["P5_cal_holm"] - piv["P4_holm_025"]
        sm_power = {"cells": int(d.notna().sum()), "mean_diff": float(d.mean()), "min_diff": float(d.min()), "max_diff": float(d.max()),
                    "mean_P5": float(piv["P5_cal_holm"].mean()), "mean_P4": float(piv["P4_holm_025"].mean()),
                    "mean_P2_bonf_nominal": float(piv.get("P2_bonf", pd.Series(dtype=float)).mean()), "mean_P3": float(piv["P3_holm"].mean())}
        json.dump(sm_power, open(os.path.join(HERE, "e3_power_P5_vs_P4.json"), "w"), indent=1)
    return sm


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "both"
    if which in ("e2", "both"):
        print(e2().to_string(max_cols=40))
    if which in ("e3", "both"):
        print(e3().to_string(max_cols=20))
