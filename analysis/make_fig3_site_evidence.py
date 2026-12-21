"""Figure 3 (final version, 20 Nov 2026): simulated evidence conditions at the PI-CAI centres' estimated values.

Inputs (simulation only, binormal calibration family; no patient-level data):
  16_CLINICAL_AI_SPRINT/research/site_evidence_profiles/site_evidence_profiles.json   (19 Nov grid, 11-120 events)
  17_FINAL_RESEARCH_POLISH/results/fig3_checks_and_sensitivity.json                 (160/240 events, checks, sensitivity)
Output: 01_REVISED_MANUSCRIPT/figures/fig3_site_evidence.pdf (+ PNG preview next to this script).
 (A) uncalibrated test, actual/nominal rejection rate at 0.005 (candidate at the margin), by events;
 (B) probability of a release claim for an update exactly as good as the current model, calibrated test at 0.05/3, for
     designs that pass the evidence screen (>= 15 events); below 15 the policy keeps the current model (probability 0);
     crosses: full procedure with parameters estimated in each simulated site;
 (C) events needed for 80% in (B): point estimate and range over the 95% confidence intervals of each centre's
     incumbent AUROC and correlation.
Usage: python3 -I make_fig3_site_evidence.py
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

from sitecal import paths as P  # noqa: E402
OLD = json.load(open(P.legacy("16_CLINICAL_AI_SPRINT", "research", "site_evidence_profiles", "site_evidence_profiles.json")))
NEW = json.load(open(P.legacy("17_FINAL_RESEARCH_POLISH", "results", "fig3_checks_and_sensitivity.json")))
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "ps.fonttype": 42})
INK, MUTED, GRID, BAND = "#1f2933", "#5f6b7a", "#e6e9ee", "#eceef1"
STYLE = {  # categorical slots shared with Figure 2; reference profiles dashed
    "RUMC": dict(color="#2a78d6", ls="-", marker="o"), "PCNN": dict(color="#1baf7a", ls="-", marker="s"),
    "ZGT": dict(color="#b7791f", ls="-", marker="^"),
    "Mature model, incremental update": dict(color="#e34948", ls="--", marker=None),
    "Mature model, less correlated update": dict(color="#9a9893", ls="--", marker=None)}
LABEL = {"RUMC": "RUMC estimates (0.70, 0.84)", "PCNN": "PCNN estimates (0.55, 0.90)",
         "ZGT": "ZGT estimates (0.83, 0.91)", "Mature model, incremental update": "Accurate, close update (0.88, 0.92)",
         "Mature model, less correlated update": "Accurate, less similar (0.88, 0.50)"}
SHORT = {"RUMC": "RUMC", "PCNN": "PCNN", "ZGT": "ZGT", "Mature model, incremental update": "Accurate,\nclose",
         "Mature model, less correlated update": "Accurate,\nless similar"}
ORDER = ["RUMC", "PCNN", "ZGT", "Mature model, incremental update", "Mature model, less correlated update"]
NOW = {"RUMC": 32, "PCNN": 15, "ZGT": 11}
TICKS = [11, 15, 30, 60, 120, 240]
curves = {p: sorted(OLD["cells"][p] + NEW["C3_extended_cells"][p], key=lambda c: c["n_pos"]) for p in OLD["cells"]}


def style(ax, letter, text, logx=True):
    ax.tick_params(colors=MUTED, length=2, width=0.5, labelcolor=INK, pad=2)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED); ax.spines[s].set_linewidth(0.5)
    ax.set_axisbelow(True)
    ax.set_title(f"{letter}  {text}", fontsize=7.5, loc="left", fontweight="bold", color=INK, pad=4)
    if logx:
        ax.set_xscale("log"); ax.set_xticks(TICKS); ax.set_xticklabels([str(t) for t in TICKS]); ax.minorticks_off()
        ax.set_xlim(10.3, 260)


def screen_band(ax, text, y):
    ax.axvspan(10.3, 15, color=BAND, lw=0, zorder=0)
    ax.text(12.45, y, text, rotation=90, ha="center", va="center", fontsize=7, color=MUTED)


fig = plt.figure(figsize=(5.42, 4.3))
gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 0.85], wspace=0.42, hspace=0.52)
# (A) tail error of the uncalibrated test
ax = fig.add_subplot(gs[0, 0])
screen_band(ax, "below screen", 4.6)
for name in ORDER:
    rows = curves[name]
    x = np.array([r["n_pos"] for r in rows]); y = np.array([r["ratio_uncalibrated"]["0.005"] for r in rows])
    st = STYLE[name]; el = x >= 15
    ax.plot(x[el], y[el], lw=1.1, ms=2.6, color=st["color"], ls=st["ls"], marker=st["marker"], label=LABEL[name])
    ax.plot(x[x <= 15], y[x <= 15], lw=0.9, color=st["color"], ls=":", marker=None)
ax.axhline(1.0, color=MUTED, lw=0.6)
ax.set_ylim(0.5, 7.2); ax.grid(axis="y", color=GRID, lw=0.4)
ax.set_ylabel("Actual / nominal rejection rate at 0.005\n(uncalibrated test, candidate at the margin)", color=INK)
ax.set_xlabel("Patients with the outcome", color=INK)
style(ax, "A", "Can the standard p-value be trusted?")
# (B) informativeness of the calibrated test under the complete policy
ax = fig.add_subplot(gs[0, 1])
screen_band(ax, "model kept (probability 0)", 0.5)
for name in ("Mature model, less correlated update", "RUMC", "PCNN", "ZGT", "Mature model, incremental update"):
    rows = [r for r in curves[name] if r["n_pos"] >= 15]
    x = [r["n_pos"] for r in rows]; y = [r["release"]["equal (0)"]["0.05/3"] for r in rows]
    st = STYLE[name]
    ax.plot(x, y, lw=1.1, ms=2.6, color=st["color"], ls=st["ls"], marker=st["marker"])
    if name in NOW:
        if NOW[name] >= 15:
            yi = float(np.interp(np.log(NOW[name]), np.log(x), y))
            ax.plot([NOW[name]], [yi], marker=st["marker"], ms=6, mfc="white", mec=st["color"], mew=1.2, ls="none", zorder=4)
        else:
            ax.plot([NOW[name]], [0.0], marker=st["marker"], ms=6, mfc="white", mec=st["color"], mew=1.2, ls="none", zorder=4, clip_on=False)
chk = NEW["C1_full_procedure_checks"]
pts = [(17, chk["F1 accurate model, close update 17/76"]["full_procedure"]["equal (0)"]["0.05/3"]),
       (32, chk["RUMC 32/76 (19 Nov)"]["plugin_procedure"]["equal (0)"]["0.05/3"]),
       (50, chk["F2 ZGT 50/168"]["full_procedure"]["equal (0)"]["0.05/3"])]
ax.plot([p[0] for p in pts], [p[1] for p in pts], ls="none", marker="x", ms=4.5, mew=1.1, color=INK, zorder=5)
ax.axhline(0.8, color=MUTED, lw=0.6, ls=":")
ax.set_ylim(0, 1.0); ax.grid(axis="y", color=GRID, lw=0.4)
ax.set_ylabel("Probability of a release claim at 0.05/3\n(update exactly as good as current model)", color=INK)
ax.set_xlabel("Patients with the outcome", color=INK)
style(ax, "B", "Is a valid decision informative?")
# (C) events needed and their sensitivity to the centre's estimates
ax = fig.add_subplot(gs[1, 0])
need = NEW["events_needed_80pct_base_profiles_15_to_240"]; sens = NEW["C2_parameter_sensitivity"]
order = ["ZGT", "PCNN", "RUMC", "Mature model, incremental update", "Mature model, less correlated update"]
for i, name in enumerate(order):
    yv = len(order) - 1 - i; st = STYLE[name]; pt = need[name]["equal (0) | alpha 0.05/3"]
    if name in sens:
        r = sens[name]["events_needed_range"]["0.05/3"]
        ax.plot([r["min"], r["max"]], [yv, yv], color=st["color"], lw=2.2, alpha=0.45, solid_capstyle="butt")
        ax.text(r["max"] * 1.07, yv, f"{r['min']:.0f}–{r['max']:.0f}", va="center", fontsize=7, color=MUTED)
    ax.plot([pt], [yv], marker=st["marker"] or "D", ms=4 if st["marker"] else 3.4, color=st["color"], ls="none")
    ax.text(pt, yv + 0.3, f"{pt:.0f}", ha="center", va="bottom", fontsize=7, color=INK)
ax.set_yticks(range(len(order))); ax.set_yticklabels([SHORT[n] for n in reversed(order)])
ax.set_ylim(-0.6, len(order) - 0.3); ax.grid(axis="x", color=GRID, lw=0.4)
style(ax, "C", "Events needed for 0.8 in B")
ax.set_xticks([15, 30, 60, 120, 240]); ax.set_xticklabels(["15", "30", "60", "120", "240"]); ax.set_xlim(13, 420)
ax.set_xlabel("Patients with the outcome", color=INK)
h, l = fig.axes[0].get_legend_handles_labels()
h += [Line2D([], [], ls="none", marker="x", ms=4.5, mew=1.1, color=INK),
      Line2D([], [], color=MUTED, lw=2.2, alpha=0.45), Patch(facecolor=BAND, edgecolor="none")]
l += ["Full procedure, estimated values (B)", "Sensitivity range over input CIs (C)", "Below the evidence screen"]
lax = fig.add_subplot(gs[1, 1]); lax.axis("off")
lax.legend(h, l, loc="center left", ncol=1, frameon=False, fontsize=7, handlelength=2.0, borderaxespad=0.0,
           bbox_to_anchor=(-0.16, 0.47), labelspacing=0.42, title="(incumbent AUROC, correlation)",
           title_fontsize=7, alignment="left")
fig.subplots_adjust(left=0.12, right=0.99, top=0.94, bottom=0.085)
out = P.legacy("01_REVISED_MANUSCRIPT", "figures", "fig3_site_evidence.pdf")
fig.savefig(out); fig.savefig(P.legacy("17_FINAL_RESEARCH_POLISH", "figures", "fig3_site_evidence_preview.png"), dpi=220)
print("written", out)
