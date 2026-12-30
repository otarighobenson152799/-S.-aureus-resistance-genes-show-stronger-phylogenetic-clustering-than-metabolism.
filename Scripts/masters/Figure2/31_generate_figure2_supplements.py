#!/usr/bin/env python3
"""Supplements for Figure 2: MecC exploratory (S2) and unadjusted/top reactions (S3)."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
SRC = ROOT / "figures" / "source_data"
SUP = ROOT / "figures" / "supplementary"
PDF = ROOT / "figures" / "pdf"
SVG = ROOT / "figures" / "svg"
for d in (SUP, PDF, SVG):
    d.mkdir(parents=True, exist_ok=True)

COL_MRSA = "#B2182B"
COL_MSSA = "#2166AC"
COL_MECC = "#7B3294"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9.5,
    "axes.titlesize": 10.5, "axes.titleweight": "bold",
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8.5,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "savefig.dpi": 300, "figure.dpi": 150,
})


def clean(s, n=36):
    s = str(s)
    return s if len(s) <= n else s[:n - 1] + "…"


# ---------------------------------------------------------------------------
# S2 — MecC vs mecA exploratory
# ---------------------------------------------------------------------------
mecc = pd.read_csv(SRC / "figure2_panelD_mecc.csv")
fig = plt.figure(figsize=(9, 6))
ax = fig.add_subplot(111)
m = mecc.iloc[::-1].reset_index(drop=True)
y = np.arange(len(m))
ax.hlines(y, m.MecC_prevalence * 100, m.MecA_prevalence * 100, color="#BDBDBD", lw=1.2, zorder=1)
ax.scatter(m.MecC_prevalence * 100, y, s=50, color=COL_MECC, zorder=3, label="MecC (n=9)")
ax.scatter(m.MecA_prevalence * 100, y, s=50, color=COL_MRSA, zorder=3, label="mecA+ (n=1,690)")
ax.set_yticks(y)
ax.set_yticklabels([clean(x, 38) for x in m.short_name], fontsize=8)
ax.set_xlim(-3, 103)
ax.set_xlabel("Reaction prevalence (%)")
ax.set_ylim(-0.8, len(m) - 0.2)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False,
          fontsize=8.5)
fig.suptitle("Supplementary Figure S2. Exploratory MecC vs mecA+ metabolic comparison",
             fontsize=14, fontweight="bold", y=0.985)
fig.text(0.5, 0.955,
         "n = 9 MecC (all SCCmec XI(8E)) vs 1,690 mecA+ genomes; 78 significant (63 MecC-enriched, 15 MecA-enriched); exploratory; lineage-structured",
         ha="center", va="top", fontsize=8.5, color="#555555")
out = SUP / "FigureS2_mecc_metabolic_exploratory"
fig.savefig(out.with_suffix(".png"), bbox_inches="tight", facecolor="white")
fig.savefig(PDF / "FigureS2_mecc_metabolic_exploratory.pdf", bbox_inches="tight", facecolor="white")
fig.savefig(SVG / "FigureS2_mecc_metabolic_exploratory.svg", bbox_inches="tight", facecolor="white")
plt.close(fig)

# ---------------------------------------------------------------------------
# S3 — unadjusted divergence and top reaction differences
# ---------------------------------------------------------------------------
div = pd.read_csv(SRC / "figure2_panelA_divergence.csv")
top = pd.read_csv(SRC / "figure2_panelB_top40.csv")
div["neglogq"] = -np.log10(div.p_adjusted.clip(lower=1e-300))
div["diff_pct"] = (div.MRSA_prevalence - div.MSSA_prevalence) * 100
div["category"] = np.where(div.p_adjusted >= 0.05, "Not significant",
                           np.where(div.odds_ratio > 1, "MRSA-enriched", "MSSA-enriched"))
fig = plt.figure(figsize=(12, 10.5))
gs = GridSpec(2, 1, figure=fig, left=0.08, right=0.975, top=0.92, bottom=0.07,
              height_ratios=[1, 1.25], hspace=0.30)
ax1 = fig.add_subplot(gs[0, 0])
for cat, color, alpha, z in [("Not significant", "#C9C9C9", 0.45, 1),
                             ("MSSA-enriched", COL_MSSA, 0.65, 2),
                             ("MRSA-enriched", COL_MRSA, 0.65, 3)]:
    s = div[div.category == cat]
    ax1.scatter(s.diff_pct, np.minimum(s.neglogq, 20), s=10, color=color, alpha=alpha,
                edgecolors="none", zorder=z)
ax1.axhline(-np.log10(0.05), color="#777777", lw=0.8, ls="--")
ax1.axvline(0, color="#777777", lw=0.8, ls="--")
ax1.set_xlim(-55, 55); ax1.set_ylim(0, 21)
ax1.set_xlabel("MRSA − MSSA difference in prevalence (percentage points)")
ax1.set_ylabel("−log10 FDR-adjusted P")
from matplotlib.lines import Line2D
leg_handles = [
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#A61C3C", markersize=5.5, label="MRSA-enriched (n=177)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#1F65A6", markersize=5.5, label="MSSA-enriched (n=472)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#BDBDBD", markersize=5.5, label="Not significant (n=1,761)"),
    Line2D([0], [0], color="#777777", lw=0.9, ls="--", label="BH FDR = 0.05"),
]
ax1.legend(handles=leg_handles, loc="upper left", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=7.5, borderpad=0.4, labelspacing=0.28, handletextpad=0.5)
ax1.set_title("Unadjusted reaction divergence (2,410 filtered; 177/472)", fontsize=10.5)
ax1.text(0.98, 0.96, "3,225 tested\n2,410 filtered", transform=ax1.transAxes,
         ha="right", va="top", fontsize=7.5, color="#333333",
         bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CCCCCC", alpha=0.9))

ax2 = fig.add_subplot(gs[1, 0])
mr = top[top.direction == "MRSA-enriched"].nsmallest(10, "panel_rank")
ms = top[top.direction == "MSSA-enriched"].nsmallest(10, "panel_rank")
sub = pd.concat([mr, ms], ignore_index=True)
yy = np.arange(len(sub))
ax2.barh(yy, sub.diff_pct, color=[COL_MRSA] * len(mr) + [COL_MSSA] * len(ms),
         height=0.68, edgecolor="white", lw=0.4)
ax2.set_yticks(yy)
ax2.set_yticklabels([clean(x, 40) for x in sub.short_name], fontsize=7.5)
ax2.invert_yaxis()
ax2.axhline(9.5, color="#BDBDBD", lw=0.8)
ax2.axvline(0, color="#777777", lw=0.7)
ax2.set_xlim(-42, 42)
ax2.set_xlabel("Unadjusted MRSA − MSSA difference (percentage points)")
from matplotlib.patches import Patch
bar_handles = [
    Patch(facecolor="#A61C3C", label="MRSA-enriched"),
    Patch(facecolor="#1F65A6", label="MSSA-enriched"),
]
ax2.legend(handles=bar_handles, loc="lower right", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=8.0, borderpad=0.45, labelspacing=0.3)
ax2.set_title("Top 10 MRSA- and 10 MSSA-enriched reactions (unadjusted)", fontsize=10.5)
fig.suptitle("Supplementary Figure S2. Unadjusted reaction divergence and top reaction differences",
             fontsize=14, fontweight="bold", y=0.985)
fig.text(0.5, 0.955,
         "Full top 20+20 selection and top-40 source table accompany this supplement; the main Figure 2 uses CC-adjusted associations",
         ha="center", va="top", fontsize=8.5, color="#555555")
out = SUP / "FigureS2_unadjusted_metabolic_divergence"
fig.savefig(out.with_suffix(".png"), bbox_inches="tight", facecolor="white")
fig.savefig(PDF / "FigureS2_unadjusted_metabolic_divergence.pdf", bbox_inches="tight", facecolor="white")
fig.savefig(SVG / "FigureS2_unadjusted_metabolic_divergence.svg", bbox_inches="tight", facecolor="white")
plt.close(fig)
print("wrote S2 and S3")
