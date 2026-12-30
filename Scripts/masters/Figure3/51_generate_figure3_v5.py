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

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
SRC = ROOT / "figures" / "source_data"
MAIN = ROOT / "figures" / "main"
PDF = ROOT / "figures" / "pdf"
SVG = ROOT / "figures" / "svg"

COL_MRSA = "#D55E00"
COL_MSSA = "#0072B2"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10.2, "axes.labelsize": 10.6,
    "axes.titlesize": 11.2, "axes.titleweight": "bold",
    "xtick.labelsize": 9.8, "ytick.labelsize": 9.8, "legend.fontsize": 9.2,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "savefig.dpi": 600, "figure.dpi": 150,
})

a = pd.read_csv(SRC / "figure3_v3_panelA_acquired.csv")
b = pd.read_csv(SRC / "figure3_v3_panelB_class_acquired.csv")
c = pd.read_csv(SRC / "figure3_v3_panelC_sccmec_cc_counts.csv", index_col=0)
ccn = pd.read_csv(SRC / "figure3_v3_panelC_cc_counts.csv").set_index("cc")
cpct = pd.read_csv(SRC / "figure3_v3_panelC_sccmec_cc_pct.csv", index_col=0)
e = pd.read_csv(SRC / "figure3_v4_panelD_profiles.csv")
emat = pd.read_csv(SRC / "figure3_v4_panelD_matrix.csv")
escc = pd.read_csv(SRC / "figure3_v5_panelD_sccmec.csv")


def panel_title(ax, letter, title, x=-0.02, y=1.05, title_x=0.055):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=12, fontweight="bold",
            va="bottom", ha="left", color="#111111")
    ax.text(x + title_x, y - 0.006, title, transform=ax.transAxes, fontsize=10.5,
            fontweight="bold", va="bottom", ha="left", color="#111111")


fig = plt.figure(figsize=(11.5, 15.0))
outer = GridSpec(3, 1, figure=fig, left=0.09, right=0.99, top=0.92, bottom=0.055,
                 hspace=0.30, height_ratios=[1.0, 0.95, 1.45])
row1 = outer[0].subgridspec(1, 2, width_ratios=[1.0, 1.05], wspace=0.58)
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
axA.set_yticks(y); axA.set_yticklabels([f"{g} ({int(n):,})" for g, n in zip(aa.gene, aa.overall_n)], fontsize=10.2)
axA.set_xlim(-2, 102); axA.set_xlabel("Genomes carrying gene (%)")
axA.legend(loc="lower right", bbox_to_anchor=(0.98, 0.12), frameon=True,
           facecolor="white", edgecolor="#CCCCCC", fontsize=8.0)
axA.grid(axis="x", alpha=0.18); axA.set_axisbelow(True); axA.spines["top"].set_visible(False); axA.spines["right"].set_visible(False)

# B
axB = fig.add_subplot(row1[0, 1])
axB.text(-0.02, 1.04, "B", transform=axB.transAxes, fontsize=12, fontweight="bold",
         va="bottom", ha="right")
axB.set_title("  AMR-associated gene prevalence by antimicrobial class", loc="left", fontsize=10.5,
              fontweight="bold", pad=8)
bb = b.sort_values("overall_n")
y = np.arange(len(bb))
axB.hlines(y, bb.MSSA_pct, bb.MRSA_pct, color="#BDBDBD", lw=1.1)
axB.scatter(bb.MSSA_pct, y, s=36, color=COL_MSSA, zorder=3)
axB.scatter(bb.MRSA_pct, y, s=36, color=COL_MRSA, zorder=3)
axB.set_yticks(y); axB.set_yticklabels([f"{c} ({int(n):,})" for c, n in zip(bb.resistance_class, bb.overall_n)], fontsize=10.2)
axB.set_xlim(-2, 102); axB.set_xlabel("Genomes with class annotation (%)")
axB.grid(axis="x", alpha=0.18); axB.set_axisbelow(True)
axB.spines["top"].set_visible(False); axB.spines["right"].set_visible(False)
from matplotlib.lines import Line2D as _L2D
axB.legend(handles=[
    _L2D([0], [0], marker="o", color="w", markerfacecolor=COL_MSSA, markersize=5.6, label="MSSA (n=2,000)"),
    _L2D([0], [0], marker="o", color="w", markerfacecolor=COL_MRSA, markersize=5.6, label="MRSA (n=1,699)"),
], loc="lower right", bbox_to_anchor=(0.99, 0.085), frameon=False, fontsize=7.8)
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
        if v >= 1:
            axC.text(j, i, f"{v:.0f}%", ha="center", va="center", fontsize=9.5,
                     color="white" if v > 55 else "#222222")
prev = pd.read_csv(SRC / "figure3_v4_panelC_prevalence.csv").set_index("cc").loc[c.index]
axC.set_xticks(np.arange(len(c.columns))); axC.set_xticklabels(c.columns, rotation=25, ha="right", fontsize=7.4)
axC.set_yticks(np.arange(len(c.index)))
axC.set_yticklabels([f"{x}\n{int(prev.loc[x, 'sccmec_assigned'])}/{int(prev.loc[x, 'total'])} ({prev.loc[x, 'prevalence_pct']:.0f}%)" for x in c.index], fontsize=9.0)
axC.set_xlabel("SCCmec type"); axC.set_ylabel("Clonal complex (SCCmec-assigned)")
axC.spines["top"].set_visible(False); axC.spines["right"].set_visible(False)
cbar = fig.colorbar(im, ax=axC, fraction=0.020, pad=0.02)
cbar.set_label("Within-CC SCCmec composition (%)", fontsize=10.0, labelpad=10); cbar.ax.tick_params(labelsize=9.0)
# D
egrid = row3[0, 0].subgridspec(1, 4, width_ratios=[0.13, 0.15, 0.45, 0.27], wspace=0.05)
axEbar = fig.add_subplot(egrid[0, 0])
axEms = fig.add_subplot(egrid[0, 1])
axE = fig.add_subplot(egrid[0, 2])
axEcomp = fig.add_subplot(egrid[0, 3])

yy = np.arange(len(e))
axEbar.barh(yy, e.genomes, color="#4D4D4D", height=0.55)
axEbar.set_yticks(yy); axEbar.set_yticklabels(e.profile_id, fontsize=10.0); axEbar.invert_yaxis()
axEbar.set_xlabel("Genomes"); axEbar.set_title("Profile size", fontsize=8.0, fontweight="bold", pad=4)
for i, v in enumerate(e.genomes):
    axEbar.text(v + 7, i, f"{int(v):,}", va="center", ha="left", fontsize=6.6)
axEbar.set_xlim(0, e.genomes.max() * 1.35)
# MRSA/MSSA composition
mr = e.MRSA.values / e.genomes.values * 100
axEms.barh(yy, mr, color=COL_MRSA, height=0.55)
axEms.barh(yy, 100 - mr, left=mr, color=COL_MSSA, height=0.55)
axEms.set_yticks([]); axEms.invert_yaxis(); axEms.set_xlim(0, 100)
axEms.set_xlabel("MRSA / MSSA (%)")
from matplotlib.patches import Patch as _Patch
axEms.legend(handles=[_Patch(facecolor=COL_MRSA,label="MRSA"),_Patch(facecolor=COL_MSSA,label="MSSA")],loc="upper center",bbox_to_anchor=(0.5,-0.115),ncol=2,frameon=False,fontsize=7.6,handlelength=1.1,columnspacing=0.9); axEms.set_title("MRSA / MSSA", fontsize=8.0, fontweight="bold", pad=4)

# gene matrix
M = emat.drop(columns=["profile_id"]).values.astype(float)
axE.imshow(M, aspect="auto", cmap="Blues", vmin=0, vmax=1)
axE.set_yticks([]); axE.set_xticks(np.arange(M.shape[1]))
axE.set_xticklabels(emat.columns[1:], rotation=90, ha="center", va="top", fontsize=10.2)
axE.set_title("AMR genes", fontsize=8.0, fontweight="bold", pad=4)
for i in range(len(e) - 1):
    axE.axhline(i + 0.5, color="#E6E6E6", lw=0.3)
from matplotlib.patches import Patch as _Patch3
axE.legend(handles=[_Patch3(facecolor="#0B3C6D",label="Gene present"),_Patch3(facecolor="#EAEAEA",edgecolor="#CCCCCC",label="Gene absent")],loc="upper left",bbox_to_anchor=(0.0,-0.44),ncol=2,frameon=False,fontsize=7.6,handlelength=1.1,columnspacing=1.0)
axE.set_xlabel("20 non-mec acquired AMR genes")

# SCCmec composition
comp_cats = ["Not assigned", "IV(2B)", "II(2A)", "V(5C2&5)", "III(3A)", "I(1B)", "V(5C2)", "IV(2B&5)", "Other SCCmec"]
comp_colors = ["#D9D9D9", "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442", "#332288"]
scc = escc.set_index("profile_id").loc[e.profile_id]
tot = scc[comp_cats].sum(axis=1).values
left = np.zeros(len(scc))
for cat, col in zip(comp_cats, comp_colors):
    vals = scc[cat].values / tot * 100
    axEcomp.barh(np.arange(len(scc)), vals, left=left, color=col, height=0.62, label=cat)
    left += vals
for axx in [axEbar, axEms, axEcomp]:
    for i in range(1, len(e), 2):
        axx.axhspan(i - 0.5, i + 0.5, color="#F4F4F4", zorder=0)
for axx in [axEbar, axEms, axE, axEcomp]:
    axx.spines["top"].set_visible(False); axx.spines["right"].set_visible(False)
axEcomp.set_yticks([]); axEcomp.invert_yaxis(); axEcomp.set_xlim(0, 100)
axEcomp.set_xlabel("SCCmec composition (%)")
axEcomp.set_title("SCCmec composition", fontsize=8.0, fontweight="bold", pad=4)
axEcomp.legend(loc="upper center", bbox_to_anchor=(0.5, -0.19), ncol=3, frameon=False, fontsize=10.0)
axEcomp.tick_params(axis="y", labelleft=False)
bbox_d = row3[0, 0].get_position(fig)
fig.text(bbox_d.x0 - 0.035, bbox_d.y1 + 0.010, "D", fontsize=12, fontweight="bold", va="bottom", ha="left", color="#111111")
fig.text(bbox_d.x0 + 0.070, bbox_d.y1 + 0.010, "AMR profiles and SCCmec composition", fontsize=10.5, fontweight="bold", va="bottom", ha="left", color="#111111")

fig.suptitle("Figure 3. Antimicrobial resistance determinants and SCCmec diversity across 3,699 Staphylococcus aureus genomes",
             fontsize=13.0, fontweight="bold", y=0.985)
fig.text(0.5, 0.958,
         "Genomically classified MRSA n=1,699 (1,690 mecA incl. 1 mecA+mecC2; 9 mecC-only)  |  MSSA n=2,000  |  67 acquired AMR genes  |  1,700 SCCmec-assigned",
         ha="center", va="top", fontsize=9.5, color="#555555")

out_png = MAIN / "Figure3_amr_sccmec_landscape.png"
out_pdf = PDF / "Figure3_amr_sccmec_landscape.pdf"
out_svg = SVG / "Figure3_amr_sccmec_landscape.svg"
fig.savefig(out_png, bbox_inches="tight", facecolor="white")
fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
fig.savefig(out_svg, bbox_inches="tight", facecolor="white")
print("saved", out_png)
