#!/usr/bin/env python3
"""Figure 3 v2 — redesigned AMR/SCCmec architecture."""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from matplotlib.colors import LogNorm

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
SRC = ROOT / "figures" / "source_data"
MAIN = ROOT / "figures" / "main"
PDF = ROOT / "figures" / "pdf"
SVG = ROOT / "figures" / "svg"

COL_MRSA = "#B2182B"
COL_MSSA = "#2166AC"
COL_NS = "#BDBDBD"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.0, "axes.labelsize": 9.5,
    "axes.titlesize": 10.5, "axes.titleweight": "bold",
    "xtick.labelsize": 8.2, "ytick.labelsize": 8.2, "legend.fontsize": 8.2,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "savefig.dpi": 300, "figure.dpi": 150,
})

a = pd.read_csv(SRC / "figure3_v2_panelA_genes.csv")
b = pd.read_csv(SRC / "figure3_v2_panelB_classes.csv")
c = pd.read_csv(SRC / "figure3_v2_panelC_sccmec_mec.csv")
d = pd.read_csv(SRC / "figure3_v2_panelD_sccmec.csv")
e = pd.read_csv(SRC / "figure3_v2_panelE_profiles.csv")
emat = pd.read_csv(SRC / "figure3_v2_panelE_matrix.csv")
escc = pd.read_csv(SRC / "figure3_v2_panelE_sccmec.csv")
esum = pd.read_csv(SRC / "figure3_v2_panelE_summary.csv").set_index("metric")["value"]


def panel_title(ax, letter, title, x=-0.02, y=1.05, title_x=0.055):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=15, fontweight="bold",
            va="bottom", ha="left", color="#111111")
    ax.text(x + title_x, y - 0.006, title, transform=ax.transAxes, fontsize=10.5,
            fontweight="bold", va="bottom", ha="left", color="#111111")


def scc_short(x):
    if x == "Not Assigned":
        return "Not assigned"
    return x.replace("SCCmec_type_", "").replace("(2B&5)", "(2B&5)").replace("(8E)", "(8E)")

fig = plt.figure(figsize=(14, 17.5))
outer = GridSpec(3, 1, figure=fig, left=0.09, right=0.99, top=0.92, bottom=0.055,
                 hspace=0.33, height_ratios=[1.0, 0.95, 1.0])
row1 = outer[0].subgridspec(1, 2, width_ratios=[0.50, 0.50], wspace=0.30)
row2 = outer[1].subgridspec(1, 2, width_ratios=[0.48, 0.52], wspace=0.34)
row3 = outer[2].subgridspec(1, 1)

# ---------------------------------------------------------------------------
# A — AMR gene prevalence, MRSA vs MSSA
# ---------------------------------------------------------------------------
axA = fig.add_subplot(row1[0, 0])
panel_title(axA, "A", "AMR-associated gene prevalence in MRSA and MSSA")
aa = a.sort_values("overall_n")
y = np.arange(len(aa))
axA.hlines(y, aa.MSSA_pct, aa.MRSA_pct, color="#BDBDBD", lw=1.1, zorder=1)
axA.scatter(aa.MSSA_pct, y, s=38, color=COL_MSSA, zorder=3, label="MSSA (n=2,000)")
axA.scatter(aa.MRSA_pct, y, s=38, color=COL_MRSA, zorder=3, label="MRSA (n=1,699)")
axA.set_yticks(y)
axA.set_yticklabels([f"{g} ({int(n):,})" for g, n in zip(aa.gene, aa.overall_n)], fontsize=7.7)
axA.set_xlim(-2, 102); axA.set_xlabel("Genomes carrying gene (%)")
axA.legend(loc="lower right", frameon=False, fontsize=7.8)
axA.grid(axis="x", alpha=0.18); axA.set_axisbelow(True)

# ---------------------------------------------------------------------------
# B — resistance classes, MRSA vs MSSA
# ---------------------------------------------------------------------------
axB = fig.add_subplot(row1[0, 1])
panel_title(axB, "B", "Resistance-class prevalence in MRSA and MSSA")
bb = b.sort_values("overall_n")
y = np.arange(len(bb))
axB.hlines(y, bb.MSSA_pct, bb.MRSA_pct, color="#BDBDBD", lw=1.1, zorder=1)
axB.scatter(bb.MSSA_pct, y, s=38, color=COL_MSSA, zorder=3)
axB.scatter(bb.MRSA_pct, y, s=38, color=COL_MRSA, zorder=3)
axB.set_yticks(y)
axB.set_yticklabels([f"{c} ({int(n):,})" for c, n in zip(bb.resistance_class, bb.overall_n)], fontsize=7.7)
axB.set_xlim(-2, 102); axB.set_xlabel("Genomes with class annotation (%)")
axB.grid(axis="x", alpha=0.18); axB.set_axisbelow(True)
axB.text(0.98, 0.02, "Classes non-exclusive", transform=axB.transAxes, ha="right", va="bottom",
         fontsize=7.2, color="#555555")

# ---------------------------------------------------------------------------
# C — SCCmec type x mec profile (top marginal profile totals)
# ---------------------------------------------------------------------------
c = c.rename(columns={"sccmec": "sccmec"})
cc = c.copy()
cc["label"] = cc.sccmec.map(scc_short)
profile_cols = ["Neither detected", "mecA-only", "mecC-only", "mecA+mecC2"]
profile_colors = ["#BDBDBD", COL_MRSA, "#7B3294", "#E08214"]
ctot = cc[profile_cols].sum()
axC = fig.add_subplot(row2[0, 0])
panel_title(axC, "C", "SCCmec type by methicillin-resistance determinant")
xx = np.arange(4)
mat = cc[profile_cols].values.astype(float)
im = axC.imshow(np.log10(mat + 1), aspect="auto", cmap="Blues", vmin=0, vmax=np.log10(2001))
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        v = int(mat[i, j])
        if v > 0:
            axC.text(j, i, f"{v:,}", ha="center", va="center", fontsize=6.6,
                     color="white" if v > 200 else "#222222")
axC.set_xticks(xx); axC.set_xticklabels([f"{p}\n(n={int(v):,})" for p, v in zip(profile_cols, ctot.values)], fontsize=7.5)
axC.set_yticks(np.arange(len(cc))); axC.set_yticklabels(cc.label, fontsize=7.6)
axC.set_ylabel("SCCmec type")
cbar = fig.colorbar(im, ax=axC, fraction=0.045, pad=0.03)
cbar.set_label("log10(count + 1)", fontsize=7.5)
cbar.ax.tick_params(labelsize=6.6)

# ---------------------------------------------------------------------------
# D — SCCmec type distribution
# ---------------------------------------------------------------------------
axD = fig.add_subplot(row2[0, 1])
panel_title(axD, "D", "SCCmec type distribution")
dd = d.sort_values("genomes")
y = np.arange(len(dd))
axD.barh(y, dd.genomes, color="#2166AC", height=0.65)
axD.set_yticks(y); axD.set_yticklabels(dd.label, fontsize=7.6)
axD.set_xlabel("Number of genomes")
for i, v in enumerate(dd.genomes):
    axD.text(v + 18, i, f"{int(v):,}", va="center", ha="left", fontsize=7.0)
axD.set_xlim(0, dd.genomes.max() * 1.25)
axD.grid(axis="x", alpha=0.18); axD.set_axisbelow(True)

# ---------------------------------------------------------------------------
# E — AMR profile clusters (top 20 profiles), with SCCmec composition
# ---------------------------------------------------------------------------
egrid = row3[0, 0].subgridspec(1, 3, width_ratios=[0.16, 0.50, 0.34], wspace=0.06)
axEbar = fig.add_subplot(egrid[0, 0])
axE = fig.add_subplot(egrid[0, 1])
axEcomp = fig.add_subplot(egrid[0, 2])
panel_title(axEbar, "E", "AMR profile clusters", title_x=0.09)
yy = np.arange(len(e))
axEbar.barh(yy, e.genomes, color="#4D4D4D", height=0.55)
axEbar.set_yticks(yy); axEbar.set_yticklabels(e.profile_id, fontsize=7.2)
axEbar.invert_yaxis()
axEbar.set_xlabel("Genomes")
axEbar.set_title("Profile size", fontsize=8.2, fontweight="bold", pad=4)
for i, v in enumerate(e.genomes):
    axEbar.text(v + 8, i, f"{int(v):,}", va="center", ha="left", fontsize=6.6)
axEbar.set_xlim(0, e.genomes.max() * 1.35)

M = emat.drop(columns=["profile_id"]).values.astype(float)
axE.imshow(M, aspect="auto", cmap="Blues", vmin=0, vmax=1)
axE.set_yticks([])
axE.set_xticks(np.arange(M.shape[1]))
axE.set_xticklabels(emat.columns[1:], rotation=45, ha="right", fontsize=7.0)
axE.set_title("AMR genes", fontsize=8.2, fontweight="bold", pad=4)
axE.set_xlabel("20 variable AMR-associated genes")
axE.set_ylabel("Top 20 profiles")

comp_cats = ["Not assigned", "IV(2B)", "II(2A)", "V(5C2&5)", "III(3A)", "I(1B)", "XI(8E)", "Other SCCmec"]
comp_colors = ["#BDBDBD", "#B2182B", "#D6604D", "#F4A582", "#2166AC", "#4393C3", "#7B3294", "#999999"]
scc = escc.set_index("profile_id").loc[e.profile_id]
tot = scc[comp_cats].sum(axis=1).values
left = np.zeros(len(scc))
for cat, col in zip(comp_cats, comp_colors):
    vals = scc[cat].values / tot * 100
    axEcomp.barh(np.arange(len(scc)), vals, left=left, color=col, height=0.62, label=cat)
    left += vals
axEcomp.set_yticks([]); axEcomp.invert_yaxis()
axEcomp.set_xlim(0, 100); axEcomp.set_xlabel("SCCmec composition (%)")
axEcomp.set_title("SCCmec composition", fontsize=8.2, fontweight="bold", pad=4)
axEcomp.legend(loc="lower center", bbox_to_anchor=(0.5, -0.43), ncol=4, frameon=False, fontsize=6.9)
axEcomp.tick_params(axis="y", labelleft=False)

fig.suptitle("Antimicrobial resistance and SCCmec architecture in 3,699 Staphylococcus aureus genomes",
             fontsize=17, fontweight="bold", y=0.985)
fig.text(0.5, 0.958,
         "MRSA n=1,699  |  MSSA n=2,000  |  73 AMR genes  |  1,700 SCCmec-assigned  |  1,999 SCCmec not assigned  |  top 20 AMR profiles = 65.9% of genomes",
         ha="center", va="top", fontsize=8.8, color="#555555")

out_png = MAIN / "Figure3_amr_sccmec_landscape.png"
out_pdf = PDF / "Figure3_amr_sccmec_landscape.pdf"
out_svg = SVG / "Figure3_amr_sccmec_landscape.svg"
fig.savefig(out_png, bbox_inches="tight", facecolor="white")
fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
fig.savefig(out_svg, bbox_inches="tight", facecolor="white")
print("saved", out_png)
