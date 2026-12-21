"""Figure 2: what the site-level evidence supports -- tail error and power by number of events, incumbent AUROC,
candidate-incumbent correlation and number of tested sites. Drawn at the manuscript text width (390 pt), text >= 7 pt.

Reads archived summaries only (computes nothing new):
  e2_validity_cells.csv  component validity, 60,000 null replicates per cell (designs 15x32, 17x76, 25x75, 50x150)
  e3_family_cells.csv    direct multi-site simulation, original grid (A0 0.75, rho 0.6), 20,000 replicates per cell
Usage: python3 -I make_fig2_events.py
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from sitecal import paths as P  # noqa: E402
HERE = P.legacy("06_ROBUSTNESS_VALIDATION")
FIG = P.outdir("01_REVISED_MANUSCRIPT", "figures")
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "ps.fonttype": 42})
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#dddcd8"
A0COL = {0.62: "#1baf7a", 0.78: "#2a78d6", 0.88: "#e34948"}       # incumbent AUROC (validated categorical slots)
RHOSTY = {0.5: (0, (3, 1.6)), 0.92: "-"}                           # dashed: 0.5, solid: 0.92
SHAPE = "#eb8a17"                                                  # ROC-shape departures
KCOL = {3: "#0b0b0b", 5: "#52514e", 10: "#9a9893"}
W, H = 390 / 72, 5.10


def style(ax):
    ax.tick_params(colors=MUTED, length=2, width=0.5, labelcolor=INK, pad=2)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED); ax.spines[s].set_linewidth(0.5)
    ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)


def title(ax, letter, text):
    ax.set_title(f"{letter}  {text}", fontsize=7.5, loc="left", fontweight="bold", color=INK, pad=4)


def main():
    e2 = pd.read_csv(os.path.join(HERE, "e2_validity_cells.csv"))
    e2 = e2[~e2.infeasible.astype(bool)].copy()
    e2["npos"] = e2.design.str.split("x").str[0].astype(int)
    g = e2[e2.mech == "binormal_gauss"]
    designs = [15, 17, 25, 50]
    xt = ["15\n(32)", "17\n(76)", "25\n(75)", "50\n(150)"]
    xs = np.arange(len(designs))

    fig = plt.figure(figsize=(W, H))
    axA = fig.add_axes([0.42 / W, 2.78 / H, 2.15 / W, 1.50 / H])
    axB = fig.add_axes([3.05 / W, 2.78 / H, 2.15 / W, 1.50 / H])
    axC = fig.add_axes([0.42 / W, 0.40 / H, 2.15 / W, 1.50 / H])
    axD = fig.add_axes([3.05 / W, 0.40 / H, 2.15 / W, 1.50 / H])

    for ax, col, ttl, letter in ((axA, "p_raw_infl_10", "Uncalibrated test, level 0.005", "A"),
                                 (axB, "p_cal_infl_10", "Calibrated test, level 0.005", "B")):
        for a0 in (0.62, 0.78, 0.88):
            for rho in (0.5, 0.92):
                s = g[(g.a0 == a0) & (g.rho == rho)].set_index("npos").reindex(designs)
                ax.plot(xs, s[col].to_numpy(), color=A0COL[a0], ls=RHOSTY[rho], lw=1.0, marker="o", ms=2.4)
        ax.axhline(1.0, color=INK, lw=0.7)
        ax.set_xticks(xs); ax.set_xticklabels(xt)
        ax.set_xlabel("patients with (without) the outcome per site", labelpad=2)
        title(ax, letter, ttl); style(ax)
    axA.set_ylim(0, 5.6); axA.set_yticks([0, 1, 2, 3, 4, 5])
    axA.text(-0.12, 0.93, "nominal", fontsize=7, color=INK, ha="left", va="top")
    axA.set_ylabel("actual / nominal rejection rate")
    # B: ROC-shape departures, maximum over incumbent AUROC and correlation at each design
    for m, mk in (("crossing_roc", "^"), ("uneq_var_b0.6", "v")):
        s = e2[e2.mech == m].groupby("npos")["p_cal_infl_10"].max().reindex(designs)
        axB.scatter(xs, s.to_numpy(), marker=mk, s=11, color=SHAPE, lw=0, zorder=3)
    axB.axhline(1.2, color=MUTED, lw=0.6, ls=(0, (1, 1.5)))
    axB.text(-0.12, 1.22, "1.2", fontsize=7, color=MUTED, ha="left", va="bottom")
    axB.text(0.12, 1.02, "nominal", fontsize=7, color=INK, ha="left", va="bottom")
    axB.set_ylim(0, 2.6); axB.set_yticks([0, 0.5, 1, 1.5, 2, 2.5])
    axB.set_ylabel("actual / nominal rejection rate")

    # C: uncalibrated test at 17 positives / 76 negatives, by Holm first-step level 0.05/m
    ms = np.arange(1, 11)
    for a0 in (0.62, 0.78, 0.88):
        for rho in (0.5, 0.92):
            r = g[(g.a0 == a0) & (g.rho == rho) & (g.npos == 17)].iloc[0]
            axC.plot(ms, [r[f"p_raw_infl_{m}"] for m in ms], color=A0COL[a0], ls=RHOSTY[rho], lw=1.0, marker="o", ms=2.0)
    axC.axhline(1.0, color=INK, lw=0.7)
    axC.set_xticks([1, 2, 4, 6, 8, 10]); axC.set_xlim(0.6, 10.4)
    axC.set_ylim(0, 5.6); axC.set_yticks([0, 1, 2, 3, 4, 5])
    axC.set_xlabel("number of tested sites m (Holm first-step level 0.05/m)", labelpad=2)
    axC.set_ylabel("actual / nominal rejection rate")
    title(axC, "C", "Uncalibrated test, 17 / 76 patients"); style(axC)

    # D: per-site power of calibrated Holm at sites with a true AUROC gain of 0.05 (one site at the margin)
    e3 = pd.read_csv(os.path.join(HERE, "e3_family_cells.csv"))
    p = e3[(e3.block == "a_original_grid") & (e3.config == "one_boundary_rest_ok") & (e3.policy == "P5_cal_holm")].copy()
    p["npos"] = p.design.str.split("x").str[0].astype(int)
    dD = [15, 17, 30, 50]
    for K in (3, 5, 10):
        s = p[p.K.astype(int) == K].set_index("npos").reindex(dD)
        axD.plot(np.arange(4), s.power.to_numpy(), color=KCOL[K], lw=1.0, marker="o", ms=2.4, label=f"{K} tested sites")
    axD.set_xticks(np.arange(4)); axD.set_xticklabels(["15\n(45)", "17\n(76)", "30\n(90)", "50\n(150)"])
    axD.legend(loc="upper left", frameon=False, fontsize=7, handlelength=1.6, borderaxespad=0.2)
    axD.set_xlim(-0.25, 3.25); axD.set_ylim(0, 1); axD.set_yticks([0, 0.25, 0.5, 0.75, 1])
    axD.set_xlabel("patients with (without) the outcome per site", labelpad=2)
    axD.set_ylabel("probability of release")
    title(axD, "D", "Power of calibrated Holm, true gain 0.05"); style(axD)

    hs = [Line2D([], [], color=A0COL[a], lw=1.2, label=f"incumbent AUROC {a:.2f}") for a in (0.62, 0.78, 0.88)]
    hs += [Line2D([], [], color=MUTED, lw=1.0, ls=RHOSTY[r], label=f"correlation {r}") for r in (0.92, 0.5)]
    hs += [Line2D([], [], color=SHAPE, marker="^", ls="none", ms=3.2, label="crossing ROC curves (max.)"),
           Line2D([], [], color=SHAPE, marker="v", ls="none", ms=3.2, label="unequal variances (max.)")]
    fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(0.02 / W, 5.08 / H), ncol=3, frameon=False,
               handlelength=1.8, columnspacing=1.0, handletextpad=0.4, fontsize=7)
    fig.savefig(os.path.join(FIG, "fig2_events.pdf"))
    fig.savefig(os.path.join(FIG, "fig2_events.png"), dpi=300)
    plt.close(fig)
    # values quoted in the text (printed for the claims register)
    q = g.set_index(["npos", "a0", "rho"])
    print("raw ratio at 0.005, 15/17 positives, A0 0.88, rho 0.92:", q.loc[(15, 0.88, 0.92), "p_raw_infl_10"], q.loc[(17, 0.88, 0.92), "p_raw_infl_10"])
    print("raw ratio at 0.005, 50 positives, A0 0.88, rho 0.92:", q.loc[(50, 0.88, 0.92), "p_raw_infl_10"])
    print("raw ratio range within binormal at 0.005:", g.p_raw_infl_10.min(), g.p_raw_infl_10.max())
    print("calibrated ratio max within binormal at 0.005:", g.p_cal_infl_10.max())
    print("ROC-shape max calibrated ratio at 0.005:", e2[e2.mech.isin(["crossing_roc", "uneq_var_b0.6"])].p_cal_infl_10.max())
    print("power P5 (K=3,5,10) at 15,17,30,50 positives:")
    print(p.pivot_table(index="npos", columns="K", values="power").round(3).to_string())


if __name__ == "__main__":
    main()
    print("Figure 2 (events) written")
