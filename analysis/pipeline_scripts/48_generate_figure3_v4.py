#!/usr/bin/env python3
"""Figure 3 v3 — four-panel AMR determinants and SCCmec diversity."""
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

COL_MRSA = "#B2182B"
COL_MSSA = "#2166AC"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.0, "axes.labelsize": 9.5,
    "axes.titlesize": 10.5, "axes.titleweight": "bold",
    "xtick.labelsize": 8.2, "ytick.labelsize": 8.2, "legend.fontsize": 8.2,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "savefig.dpi": 300, "figure.dpi": 150,
})

a = pd.read_csv(SRC / "figure3_v3_panelA_acquired.csv")
b = pd.read_csv(SRC / "figure3_v3_panelB_class_acquired.csv")
c = pd.read_csv(SRC / "figure3_v3_panelC_sccmec_cc_counts.csv", index_col=0)
ccn = pd.read_csv(SRC / "figure3_v3_panelC_cc_counts.csv").set_index("cc")
cpct = pd.read_csv(SRC / "figure3_v3_panelC_sccmec_cc_pct.csv", index_col=0)
e = pd.read_csv(SRC / "figure3_v4_panelD_profiles.csv")
emat = pd.read_csv(SRC / "figure3_v4_panelD_matrix.csv")
escc = pd.read_csv(SRC / "figure3_v4_panelD_sccmec.csv")


def panel_title(ax, letter, title, x=-0.02, y=1.05, title_x=0.055):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=15, fontweight="bold",
            va="bottom", ha="left", color="#111111")
    ax.text(x + title_x, y - 0.006, title, transform=ax.transAxes, fontsize=10.5,
            fontweight="bold", va="bottom", ha="left", color="#111111")


fig = plt.figure(figsize=(14, 19.5))
outer = GridSpec(3, 1, figure=fig, left=0.09, right=0.99, top=0.92, bottom=0.055,
                 hspace=0.30, height_ratios=[1.0, 0.95, 1.38])
row1 = outer[0].subgridspec(1, 2, width_ratios=[0.50, 0.50], wspace=0.30)
row2 = outer[1].subgridspec(1, 1)
row3 = outer[2].subgridspec(1, 1)

# A
axA = fig.add_subplot(row1[0, 0])
panel_title(axA, "A", "Acquired AMR determinant prevalence in MRSA and MSSA")
aa = a.sort_values("overall_n")
y = np.arange(len(aa))
axA.hlines(y, aa.MSSA_pct, aa.MRSA_pct, color="#BDBDBD", lw=1.1)
axA.scatter(aa.MSSA_pct, y, s=36, color=COL_MSSA, zorder=3, label="MSSA (n=2,000)")
axA.scatter(aa.MRSA_pct, y, s=36, color=COL_MRSA, zorder=3, label="MRSA (n=1,699)")
axA.set_yticks(y); axA.set_yticklabels([f"{g} ({int(n):,})" for g, n in zip(aa.gene, aa.overall_n)], fontsize=8.0)
axA.set_xlim(-2, 102); axA.set_xlabel("Genomes carrying gene (%)")
axA.legend(loc="lower right", frameon=False, fontsize=7.8)
axA.grid(axis="x", alpha=0.18); axA.set_axisbelow(True)

# B
axB = fig.add_subplot(row1[0, 1])
panel_title(axB, "B", "AMR-associated gene prevalence by antimicrobial class")
bb = b.sort_values("overall_n")
y = np.arange(len(bb))
axB.hlines(y, bb.MSSA_pct, bb.MRSA_pct, color="#BDBDBD", lw=1.1)
axB.scatter(bb.MSSA_pct, y, s=36, color=COL_MSSA, zorder=3)
axB.scatter(bb.MRSA_pct, y, s=36, color=COL_MRSA, zorder=3)
axB.set_yticks(y); axB.set_yticklabels([f"{c} ({int(n):,})" for c, n in zip(bb.resistance_class, bb.overall_n)], fontsize=8.0)
axB.set_xlim(-2, 102); axB.set_xlabel("Genomes with class annotation (%)")
axB.grid(axis="x", alpha=0.18); axB.set_axisbelow(True)
axB.text(0.98, 0.02, "Classes non-exclusive; annotations, not phenotypes", transform=axB.transAxes,
         ha="right", va="bottom", fontsize=7.0, color="#555555")

# C
axC = fig.add_subplot(row2[0, 0])
panel_title(axC, "C", "SCCmec type distribution across major clonal complexes")
mat = cpct.values
im = axC.imshow(mat, aspect="auto", cmap="Blues", vmin=0, vmax=100)
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        v = mat[i, j]
        axC.text(j, i, f"{v:.0f}%", ha="center", va="center", fontsize=6.8,
                 color="white" if v > 55 else "#222222")
prev = pd.read_csv(SRC / "figure3_v4_panelC_prevalence.csv").set_index("cc").loc[c.index]
axC.set_xticks(np.arange(len(c.columns))); axC.set_xticklabels(c.columns, rotation=25, ha="right", fontsize=7.4)
axC.set_yticks(np.arange(len(c.index)))
axC.set_yticklabels([f"{x}\n{int(prev.loc[x, 'sccmec_assigned'])}/{int(prev.loc[x, 'total'])} ({prev.loc[x, 'prevalence_pct']:.0f}%)" for x in c.index], fontsize=7.0)
axC.set_xlabel("SCCmec type"); axC.set_ylabel("Clonal complex (SCCmec-assigned)")
cbar = fig.colorbar(im, ax=axC, fraction=0.020, pad=0.02)
cbar.set_label("Within-CC SCCmec composition (%)", fontsize=7.3); cbar.ax.tick_params(labelsize=6.5)
# D
egrid = row3[0, 0].subgridspec(1, 4, width_ratios=[0.13, 0.15, 0.45, 0.27], wspace=0.05)
axEbar = fig.add_subplot(egrid[0, 0])
axEms = fig.add_subplot(egrid[0, 1])
axE = fig.add_subplot(egrid[0, 2])
axEcomp = fig.add_subplot(egrid[0, 3])
panel_title(axEbar, "D", "AMR profiles and SCCmec composition", title_x=0.10)
yy = np.arange(len(e))
axEbar.barh(yy, e.genomes, color="#4D4D4D", height=0.55)
axEbar.set_yticks(yy); axEbar.set_yticklabels(e.profile_id, fontsize=7.2); axEbar.invert_yaxis()
axEbar.set_xlabel("Genomes"); axEbar.set_title("Profile size", fontsize=8.0, fontweight="bold", pad=4)
for i, v in enumerate(e.genomes):
    axEbar.text(v + 7, i, f"{int(v):,}", va="center", ha="left", fontsize=6.6)
axEbar.set_xlim(0, e.genomes.max() * 1.35)
# MRSA/MSSA composition
mr = e.MRSA.values / e.genomes.values * 100
axEms.barh(yy, mr, color=COL_MRSA, height=0.55)
axEms.barh(yy, 100 - mr, left=mr, color=COL_MSSA, height=0.55)
axEms.set_yticks([]); axEms.invert_yaxis(); axEms.set_xlim(0, 100)
axEms.set_xlabel("MRSA / MSSA (%)"); axEms.set_title("MRSA / MSSA", fontsize=8.0, fontweight="bold", pad=4)
axEms.legend(handles=[Patch(facecolor=COL_MRSA, label="MRSA"), Patch(facecolor=COL_MSSA, label="MSSA")],
             loc="lower center", bbox_to_anchor=(0.5, -0.40), ncol=2, frameon=False, fontsize=6.8)
# gene matrix
M = emat.drop(columns=["profile_id"]).values.astype(float)
axE.imshow(M, aspect="auto", cmap="Blues", vmin=0, vmax=1)
axE.set_yticks([]); axE.set_xticks(np.arange(M.shape[1]))
axE.set_xticklabels(emat.columns[1:], rotation=45, ha="right", fontsize=7.8)
axE.set_title("AMR genes", fontsize=8.0, fontweight="bold", pad=4)
axE.set_xlabel("20 variable AMR-associated genes")

# SCCmec composition
comp_cats = ["Not assigned", "IV(2B)", "II(2A)", "V(5C2&5)", "III(3A)", "I(1B)", "XI(8E)", "Other SCCmec"]
comp_colors = ["#BDBDBD", "#B2182B", "#D6604D", "#F4A582", "#2166AC", "#4393C3", "#7B3294", "#999999"]
scc = escc.set_index("profile_id").loc[e.profile_id]
tot = scc[comp_cats].sum(axis=1).values
left = np.zeros(len(scc))
for cat, col in zip(comp_cats, comp_colors):
    vals = scc[cat].values / tot * 100
    axEcomp.barh(np.arange(len(scc)), vals, left=left, color=col, height=0.62, label=cat)
    left += vals
axEcomp.set_yticks([]); axEcomp.invert_yaxis(); axEcomp.set_xlim(0, 100)
axEcomp.set_xlabel("SCCmec composition (%)")
axEcomp.set_title("SCCmec composition", fontsize=8.0, fontweight="bold", pad=4)
axEcomp.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=4, frameon=False, fontsize=6.5)
axEcomp.tick_params(axis="y", labelleft=False)

fig.suptitle("Antimicrobial resistance determinants and SCCmec diversity across 3,699 Staphylococcus aureus genomes",
             fontsize=16, fontweight="bold", y=0.985)
fig.text(0.5, 0.958,
         "Genomically classified MRSA n=1,699  |  MSSA n=2,000  |  67 acquired AMR genes  |  1,700 SCCmec-assigned  |  one SCCmec IV(2B) mec-negative retained",
         ha="center", va="top", fontsize=8.6, color="#555555")

out_png = MAIN / "Figure3_amr_sccmec_landscape.png"
out_pdf = PDF / "Figure3_amr_sccmec_landscape.pdf"
out_svg = SVG / "Figure3_amr_sccmec_landscape.svg"
fig.savefig(out_png, bbox_inches="tight", facecolor="white")
fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
fig.savefig(out_svg, bbox_inches="tight", facecolor="white")
print("saved", out_png)
