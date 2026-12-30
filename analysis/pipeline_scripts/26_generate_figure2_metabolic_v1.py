#!/usr/bin/env python3
"""Figure 2 — metabolic repertoire divergence and lineage context."""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
SRC = ROOT / "figures" / "source_data"
MAIN = ROOT / "figures" / "main"
PDF = ROOT / "figures" / "pdf"
SVG = ROOT / "figures" / "svg"
for d in (MAIN, PDF, SVG):
    d.mkdir(parents=True, exist_ok=True)

COL_MRSA = "#B2182B"
COL_MSSA = "#2166AC"
COL_MECC = "#7B3294"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 9,
    "axes.linewidth": 0.9,
    "xtick.major.width": 0.9,
    "ytick.major.width": 0.9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 300,
    "figure.dpi": 150,
})

div = pd.read_csv(SRC / "figure2_panelA_divergence.csv")
top = pd.read_csv(SRC / "figure2_panelB_top40.csv")
fdf = pd.read_csv(SRC / "figure2_panelEF_network_growth.csv")
stats = pd.read_csv(SRC / "figure2_panelEF_stats.csv")
mecc = pd.read_csv(SRC / "figure2_panelD_mecc.csv")
cc = pd.read_csv(SRC / "figure2_panelC_cc_heatmap.csv")

div["neglogq"] = -np.log10(div["p_adjusted"].clip(lower=1e-300))
div["diff_pct"] = (div["MRSA_prevalence"] - div["MSSA_prevalence"]) * 100
div["category"] = np.where(div.p_adjusted >= 0.05, "Not significant",
                           np.where(div.odds_ratio > 1, "MRSA-enriched", "MSSA-enriched"))


def panel_text(ax, letter, title, x=-0.03, y=1.06):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=16, fontweight="bold",
            va="bottom", ha="left", color="#111111")
    ax.text(x + 0.045, y - 0.005, title, transform=ax.transAxes, fontsize=11.5,
            fontweight="bold", va="bottom", ha="left", color="#111111")


def clean_name(s, n=32):
    s = str(s)
    return s if len(s) <= n else s[:n - 1] + "…"


fig = plt.figure(figsize=(18, 15.5))
gs = GridSpec(3, 2, figure=fig, left=0.09, right=0.985, top=0.905, bottom=0.055,
              height_ratios=[1, 1, 1], hspace=0.40, wspace=0.22)

# A. Reaction repertoire divergence -------------------------------------------------
axA = fig.add_subplot(gs[0, 0])
panel_text(axA, "A", "Reaction repertoire divergence")
CAP = 20
for cat, color, z, alpha in [("Not significant", "#C9C9C9", 1, 0.45),
                             ("MSSA-enriched", COL_MSSA, 2, 0.65),
                             ("MRSA-enriched", COL_MRSA, 3, 0.65)]:
    s = div[div.category == cat]
    axA.scatter(s.diff_pct, np.minimum(s.neglogq, CAP), s=11, color=color,
                alpha=alpha, edgecolors="none", zorder=z)
axA.axhline(-np.log10(0.05), color="#777777", lw=0.8, ls="--")
axA.axvline(0, color="#777777", lw=0.8, ls="--")
axA.set_xlim(-55, 55)
axA.set_ylim(0, 21)
axA.set_xlabel("MRSA − MSSA difference in prevalence (percentage points)")
axA.set_ylabel("−log10 FDR-adjusted P value")
axA.text(0.98, 0.96, "3,225 tested\n2,410 filtered", transform=axA.transAxes,
         ha="right", va="top", fontsize=8.8, color="#333333",
         bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#CCCCCC", alpha=0.9))
axA.text(0.98, 0.80, "177 MRSA", transform=axA.transAxes, ha="right", va="top",
         fontsize=8.8, color=COL_MRSA, fontweight="bold")
axA.text(0.98, 0.73, "472 MSSA", transform=axA.transAxes, ha="right", va="top",
         fontsize=8.8, color=COL_MSSA, fontweight="bold")

# B. Top 10 MRSA and top 10 MSSA reactions -----------------------------------------
axB = fig.add_subplot(gs[0, 1])
panel_text(axB, "B", "Top 10 MRSA- and 10 MSSA-enriched reactions")
mr = top[top.direction == "MRSA-enriched"].nsmallest(10, "panel_rank")
ms = top[top.direction == "MSSA-enriched"].nsmallest(10, "panel_rank")
sub = pd.concat([mr, ms], ignore_index=True)
yy = np.arange(len(sub))
axB.barh(yy, sub.diff_pct, color=[COL_MRSA] * len(mr) + [COL_MSSA] * len(ms),
         height=0.68, edgecolor="white", lw=0.4)
axB.set_yticks(yy)
axB.set_yticklabels([clean_name(x, 30) for x in sub.short_name], fontsize=7.1)
axB.invert_yaxis()
axB.axhline(9.5, color="#BDBDBD", lw=0.8)
axB.axvline(0, color="#777777", lw=0.7)
axB.set_xlim(-42, 42)
axB.set_xlabel("MRSA − MSSA difference (percentage points)", fontsize=9.5)

# C. Lineage distribution of top 10 reactions in each direction ---------------------
axC = fig.add_subplot(gs[1, 0])
panel_text(axC, "C", "Lineage distribution of top reactions")
cc_cols = ["CC8", "CC5", "CC30", "CC45", "CC1", "CC15", "CC398", "CC22", "Other", "Unassigned"]
mat = cc[cc_cols].values
im = axC.imshow(mat, aspect="auto", cmap="viridis", vmin=0, vmax=100)
axC.set_yticks(np.arange(len(cc)))
axC.set_yticklabels([clean_name(x, 30) for x in cc.short_name], fontsize=7.1)
axC.set_xticks(np.arange(len(cc_cols)))
axC.set_xticklabels(cc_cols, rotation=45, ha="right", fontsize=7.2)
axC.axhline(9.5, color="white", lw=1.2)
axC.set_xlabel("Clonal complex (CC)")
cbar = fig.colorbar(im, ax=axC, fraction=0.045, pad=0.03)
cbar.set_label("Prevalence (%)", fontsize=8)
cbar.ax.tick_params(labelsize=7)

# D. MecC versus mecA (exploratory) -------------------------------------------------
axD = fig.add_subplot(gs[1, 1])
panel_text(axD, "D", "MecC vs MecA (exploratory)")
m = mecc.iloc[::-1].reset_index(drop=True)
y = np.arange(len(m))
axD.hlines(y, m.MecC_prevalence * 100, m.MecA_prevalence * 100, color="#BDBDBD", lw=1.2, zorder=1)
axD.scatter(m.MecC_prevalence * 100, y, s=42, color=COL_MECC, zorder=3, label="MecC (n=9)")
axD.scatter(m.MecA_prevalence * 100, y, s=42, color=COL_MRSA, zorder=3, label="mecA+ (n=1,690)")
axD.set_yticks(y)
axD.set_yticklabels([clean_name(x, 30) for x in m.short_name], fontsize=7.1)
axD.set_xlim(-3, 103)
axD.set_xlabel("Reaction prevalence (%)")
axD.set_ylim(-0.8, len(m) - 0.2)
axD.text(0.02, 0.02, "78 significant: 63 MecC-enriched, 15 MecA-enriched",
         transform=axD.transAxes, ha="left", va="bottom", fontsize=7.2, color="#555555")
axD.legend(loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False,
           fontsize=7.8, handletextpad=0.2, columnspacing=0.8)

# E. Reaction repertoire size --------------------------------------------------------
axE = fig.add_subplot(gs[2, 0])
panel_text(axE, "E", "Reaction repertoire size")
groups = ["MRSA", "MSSA"]
data = [fdf.loc[fdf.group == g, "n_reactions"].dropna().values for g in groups]
bp = axE.boxplot(data, patch_artist=True, widths=0.55, showfliers=False,
                 medianprops=dict(color="black", lw=1.1),
                 boxprops=dict(lw=0.7), whiskerprops=dict(lw=0.7), capprops=dict(lw=0.7))
for patch, color in zip(bp["boxes"], [COL_MRSA, COL_MSSA]):
    patch.set_facecolor(color)
    patch.set_alpha(0.35)
axE.set_xticklabels(["MRSA\n(n=1,699)", "MSSA\n(n=2,000)"])
axE.set_ylabel("Reactions per model")
med = [np.median(x) for x in data]
axE.text(0.02, 0.97, f"median {med[0]:.0f} vs {med[1]:.0f}\nMann–Whitney P = 0.0034 (unadjusted)",
         transform=axE.transAxes, ha="left", va="top", fontsize=8.6, color="#555555")

# F. Predicted growth capacity -------------------------------------------------------
axF = fig.add_subplot(gs[2, 1])
panel_text(axF, "F", "Predicted growth capacity")
positions = [0.85, 1.15, 2.85, 3.15]
colors = [COL_MRSA, COL_MSSA, COL_MRSA, COL_MSSA]
box_data = [fdf.loc[fdf.group == "MRSA", "growth"], fdf.loc[fdf.group == "MSSA", "growth"],
            fdf.loc[fdf.group == "MRSA", "growth_lactate"], fdf.loc[fdf.group == "MSSA", "growth_lactate"]]
bp2 = axF.boxplot(box_data, positions=positions, patch_artist=True, widths=0.26,
                  showfliers=False, medianprops=dict(color="black", lw=0.9),
                  boxprops=dict(lw=0.6), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
for patch, color in zip(bp2["boxes"], colors):
    patch.set_facecolor(color)
    patch.set_alpha(0.35)
axF.set_xticks([1.0, 3.0])
axF.set_xticklabels(["Glucose", "Lactate"])
axF.set_ylabel("Predicted growth (biomass flux)")
axF.set_xlim(0.45, 3.55)
axF.text(0.02, 0.97, "All 3,699 models optimal; all predicted growth positive\nr = 0.99 (glucose vs lactate)",
         transform=axF.transAxes, ha="left", va="top", fontsize=8.6, color="#555555")
axF.text(0.02, 0.80, "MRSA vs MSSA: P = 1.8e-12 (glucose)", transform=axF.transAxes,
         ha="left", va="top", fontsize=8.2, color="#555555")
axF.legend(handles=[Patch(facecolor=COL_MRSA, alpha=0.35, label="MRSA"),
                    Patch(facecolor=COL_MSSA, alpha=0.35, label="MSSA")],
           loc="lower right", frameon=False, fontsize=8.5)

fig.suptitle("Metabolic repertoire divergence and lineage context in MRSA and MSSA",
             fontsize=20, fontweight="bold", y=0.985)
fig.text(0.5, 0.958,
         "3,699 S. aureus genomes  |  3,225 non-pseudo reactions tested  |  2,410 filtered reactions  |  "
         "MRSA (mecA+ or mecC+) n = 1,699  |  MSSA (neither) n = 2,000",
         ha="center", va="top", fontsize=11.5, color="#555555")

out_png = MAIN / "Figure2_metabolic_divergence.png"
out_pdf = PDF / "Figure2_metabolic_divergence.pdf"
out_svg = SVG / "Figure2_metabolic_divergence.svg"
fig.savefig(out_png, bbox_inches="tight", facecolor="white")
fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
fig.savefig(out_svg, bbox_inches="tight", facecolor="white")
print("saved", out_png)
print("saved", out_pdf)
print("saved", out_svg)
