#!/usr/bin/env python3
"""Figure 1 — mechanistic architecture of MRSA–MSSA metabolic divergence.

Panels:
A study design/cohort (schematic)
B full 3,699-tip core-genome cladogram coloured by mecA/mecC
C corrected metabolic reaction divergence (proper MRSA vs MSSA)
D evolutionary signal of the canonical 20+20 differential reaction panel
E phylogenetic signal of 54 AMR genes (73 screened)
F metabolic network size and predicted growth
G mecA-proximal resistance markers (H1 v2) and mecC context
H mecA selection (H2) and blaZ-loss MRSA (H5)
I integrated mechanistic model (hypothesis)
"""
from pathlib import Path
import re
import warnings

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Patch
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec

warnings.filterwarnings("ignore")

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
RES = ROOT / "results"
FIG = ROOT / "figures"
SRC = FIG / "source_data"
MAIN = FIG / "main"
PDF = FIG / "pdf"
SVG = FIG / "svg"
for d in (SRC, MAIN, PDF, SVG):
    d.mkdir(parents=True, exist_ok=True)


def trim_white_tree(src, dst, pad=30, threshold=250):
    """Crop the white R-generated tree canvas to the tree/point bounding box."""
    im = Image.open(src).convert("RGB")
    arr = np.asarray(im)
    mask = np.any(arr < threshold, axis=2)
    ys, xs = np.where(mask)
    box = (max(int(xs.min()) - pad, 0), max(int(ys.min()) - pad, 0),
           min(int(xs.max()) + pad + 1, arr.shape[1]),
           min(int(ys.max()) + pad + 1, arr.shape[0]))
    im.crop(box).save(dst)
    return dst

COL_MRSA = "#B2182B"
COL_MSSA = "#2166AC"
COL_MECC = "#7B3294"
COL_LINK = "#3B8D8B"
COL_CLONE = "#1B7837"
COL_WEAK = "#D95F02"
COL_CLUMP = "#1B7837"
COL_NEAR = "#D95F02"
COL_LOW = "#7F7F7F"
GREY = "#9E9E9E"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12.0,
    "axes.labelsize": 12.0,
    "axes.titlesize": 13.0,
    "axes.titleweight": "bold",
    "xtick.labelsize": 11.0,
    "ytick.labelsize": 11.0,
    "legend.fontsize": 10.8,
    "axes.linewidth": 1.0,
    "xtick.major.width": 1.0,
    "ytick.major.width": 1.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 300,
    "figure.dpi": 150,
})

# ---------------------------------------------------------------------------
# DATA
# ---------------------------------------------------------------------------
amr = pd.read_csv(RES / "amrfinder_presence_absence_qc3699_bare.tsv", sep="\t", index_col=0)
mrsa_mask = (amr["mecA"] == 1) | (amr["mecC"] == 1)
mssa_mask = (amr["mecA"] == 0) & (amr["mecC"] == 0)
n_meca = int((amr["mecA"] == 1).sum())
n_mecc = int((amr["mecC"] == 1).sum())
n_neither = int(((amr["mecA"] == 0) & (amr["mecC"] == 0)).sum())

tip_ann = pd.DataFrame({
    "genome": amr.index,
    "mecA": amr["mecA"].values,
    "mecC": amr["mecC"].values,
    "group": np.where(amr["mecC"].values == 1, "mecC",
                      np.where(amr["mecA"].values == 1, "mecA-positive", "mecA-negative")),
})
tip_ann.to_csv(SRC / "figure1_panelB_tip_annotations.csv", index=False)

div = pd.read_csv(RES / "mrsa_vs_mssa_metabolic_filtered_CORRECTED.tsv", sep="\t")
div["diff_pct"] = (div["MRSA_prevalence"] - div["MSSA_prevalence"]) * 100
div["neglogq"] = -np.log10(div["p_adjusted"].clip(lower=1e-300))
div["category"] = np.where(div["p_adjusted"] >= 0.05, "Not significant",
                   np.where(div["odds_ratio"] > 1, "MRSA-enriched", "MSSA-enriched"))
div.to_csv(SRC / "figure1_panelC_metabolic_divergence.csv", index=False)

h4 = pd.read_csv(RES / "h4_fritz_purvis_D_amr_classified.tsv", sep="\t")
h4["prevalence_pct"] = h4["n_pos"] / 3699 * 100
h4.to_csv(SRC / "figure1_panelE_amr_phylogenetic_signal.csv", index=False)

sel = pd.read_csv(RES / "top40_selected_reactions_CORRECTED.tsv", sep="\t")
names = pd.read_csv(RES / "top40_selected_reactions_CORRECTED_named.tsv", sep="\t")
sel = sel.merge(names[["reaction", "reaction_name"]], on="reaction", how="left")
sel["reaction_name"] = sel["reaction_name"].fillna(sel["reaction"])
d_file = RES / "metabolic_reactions_phylo_signal_CORRECTED.tsv"
dres = pd.read_csv(d_file, sep="\t") if d_file.exists() else None
if dres is not None:
    dres = dres.merge(sel[["reaction", "reaction_name", "direction", "diff_pct"]],
                      on="reaction", how="left")
    dres.to_csv(SRC / "figure1_panelD_reaction_phylogenetic_signal.csv", index=False)

# model/FBA data
qc = pd.read_csv(RES / "metabolic_model_qc.tsv", sep="\t")
qc["genome"] = qc["genome"].map(lambda x: re.search(r"(GC[AF]_\d+\.\d+)", str(x)).group(1))
g = pd.read_csv(RES / "h3_fba_growth_v3.tsv", sep="\t")
lac = pd.read_csv(RES / "h3_fba_lactate.tsv", sep="\t")
fdf = (qc[["genome", "n_reactions", "n_metabolites", "n_genes"]]
       .merge(g[["genome", "growth", "status"]], on="genome", how="left")
       .merge(lac[["genome", "growth"]].rename(columns={"growth": "growth_lactate"}),
              on="genome", how="left"))
fdf["group"] = np.where(mrsa_mask.reindex(fdf.genome).values, "MRSA", "MSSA")
fdf.to_csv(SRC / "figure1_panelF_network_growth.csv", index=False)
p_net = mannwhitneyu(fdf.loc[fdf.group == "MRSA", "n_reactions"],
                     fdf.loc[fdf.group == "MSSA", "n_reactions"],
                     alternative="two-sided").pvalue
p_growth = mannwhitneyu(fdf.loc[fdf.group == "MRSA", "growth"],
                        fdf.loc[fdf.group == "MSSA", "growth"],
                        alternative="two-sided").pvalue
f_test = pd.DataFrame({
    "test": ["Mann-Whitney U", "Mann-Whitney U"],
    "variable": ["n_reactions", "predicted growth (glucose)"],
    "MRSA_median": [fdf.loc[fdf.group == "MRSA", "n_reactions"].median(),
                    fdf.loc[fdf.group == "MRSA", "growth"].median()],
    "MSSA_median": [fdf.loc[fdf.group == "MSSA", "n_reactions"].median(),
                    fdf.loc[fdf.group == "MSSA", "growth"].median()],
    "p_two_sided": [p_net, p_growth],
    "note": ["unadjusted; lineage-confounded", "unadjusted; lineage-confounded"],
})
f_test.to_csv(RES / "figure1_panelF_group_tests.tsv", sep="\t", index=False)
f_test.to_csv(SRC / "figure1_panelF_group_tests.csv", index=False)

# H1 source counts
h1 = pd.read_csv(RES / "h1_linkage_50kb_counts.tsv", sep="\t")
marker_genes = {
    "Tn554_ant9": "ant(9)-Ia", "Tn554_ermA": "erm(A)", "pUB110_aadD1": "aadD1",
    "Tn4001_aacA": "aac(6')-Ie/aph(2'')-Ia", "pT181_tetL": "tet(L)"
}
h1["carrier_mecApos"] = h1.marker.map(lambda m: int(amr.loc[mrsa_mask, marker_genes[m]].sum()))
h1["carrier_pct"] = h1.carrier_mecApos / int(mrsa_mask.sum()) * 100
h1["linked_pct"] = h1.n_genomes_linked / int(mrsa_mask.sum()) * 100
h1.to_csv(SRC / "figure1_panelG_h1_linkage.csv", index=False)

# H2/H5 source counts
h2 = pd.DataFrame({
    "analysis": ["FEL negative (p<=0.1)", "FEL positive (p<=0.1)", "MEME episodic"],
    "count": [3, 0, 1],
})
h2.to_csv(SRC / "figure1_panelH_mecA_selection_counts.csv", index=False)
h5 = pd.read_csv(RES / "degraded_mrsa_H5_final.tsv", sep="\t")
h5_st = h5["ST"].astype(str).value_counts().rename_axis("ST").reset_index(name="genomes")
h5_st.to_csv(SRC / "figure1_panelH_h5_st_counts.csv", index=False)

# A metrics
metrics = pd.DataFrame([
    ("source_genomes", 3807, "SAURUS v0.2.2 complete genomes"),
    ("retrieved", 3801, "NCBI Datasets download; 6 unavailable"),
    ("annotated", 3801, "Bakta v1.12.2"),
    ("qc_passed", 3699, "CheckM2 >=95% completeness, <=5% contamination"),
    ("pangenome_clusters", 13460, "Panaroo strict; 1,999 core clusters"),
    ("core_genes_tree", 414, "single-copy core genes in the 3,699-genome phylogeny"),
    ("amr_genes", 73, "AMRFinderPlus presence/absence"),
    ("mecA_positive", 1690, "AMR matrix"),
    ("mecC_positive", 9, "all SCCmec XI(8E)"),
    ("carve_models", 3699, "CarveMe metabolic models"),
    ("nonpseudo_reactions", 3225, "after excluding biomass + 9 sink reactions"),
    ("filtered_metabolic_reactions", 2410, "filtered true-metabolic subset shown; tests and BH across 3,225 non-pseudo reactions"),
    ("mlst_assigned", 3470, "303 unique STs"),
    ("cc_assigned", 3133, "36 unique CCs"),
    ("spa_assigned", 3377, "778 unique spa types"),
    ("mrsa_determinant_defined", 1699, "mecA+ or mecC+"),
    ("mssa_determinant_defined", 2000, "neither mecA nor mecC"),
], columns=["metric", "value", "note"])
metrics.to_csv(SRC / "figure1_panelA_cohort_metrics.csv", index=False)

# ---------------------------------------------------------------------------
# HELPERS
# ---------------------------------------------------------------------------
fig = plt.figure(figsize=(24, 22))
gs = GridSpec(4, 3, figure=fig, left=0.04, right=0.975, top=0.93, bottom=0.035,
              hspace=0.32, wspace=0.26, height_ratios=[1.0, 1.0, 1.5, 1.5])


def panel_text(ax, letter, title, x=-0.06, y=1.055):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=20, fontweight="bold",
            va="bottom", ha="left", color="#111111")
    ax.text(x + 0.045, y - 0.005, title, transform=ax.transAxes, fontsize=13.5,
            fontweight="bold", va="bottom", ha="left", color="#111111")


def add_box(ax, x, y, w, h, title, body, fc, ec="#666666", title_size=12.1, body_size=11.0,
            title_color="#111111"):
    box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.006,rounding_size=0.016",
                         linewidth=1.0, edgecolor=ec, facecolor=fc, transform=ax.transData)
    ax.add_patch(box)
    ax.text(x + w / 2, y + h - 0.032, title, ha="center", va="top",
            fontsize=title_size, fontweight="bold", color=title_color)
    if body:
        ax.text(x + w / 2, y + (h - 0.055) / 2, body, ha="center", va="center",
                fontsize=body_size, color="#202020", linespacing=1.15)


def arrow(ax, p1, p2, color="#555555", lw=1.1, style="-|>"):
    ax.annotate("", xy=p2, xytext=p1,
                arrowprops=dict(arrowstyle=style, color=color, lw=lw,
                                shrinkA=2, shrinkB=2, mutation_scale=8))


# ---------------------------------------------------------------------------
# PANEL A — study design and data integration
# ---------------------------------------------------------------------------
axA = fig.add_subplot(gs[0, 0:2])
axA.set_xlim(0, 1)
axA.set_ylim(0, 1)
axA.axis("off")
panel_text(axA, "A", "Study design and genomic data integration")

add_box(axA, 0.015, 0.70, 0.285, 0.26, "Source dataset",
        "SAURUS v0.2.2\n3,807 complete genomes", "#F2F2F2")
add_box(axA, 0.355, 0.70, 0.285, 0.26, "Download and annotation",
        "3,801 retrieved\n3,801 Bakta-annotated\n6 not retrieved", "#E8F1FA")
add_box(axA, 0.695, 0.70, 0.290, 0.26, "Quality control",
        "3,699 passed CheckM2 (102 QC-failed)\n>=95% complete, <=5% contamination", "#EAF5E9")
arrow(axA, (0.305, 0.83), (0.350, 0.83))
arrow(axA, (0.645, 0.83), (0.690, 0.83))

add_box(axA, 0.015, 0.10, 0.225, 0.50, "Pangenome",
        "13,460 gene clusters\n1,999 core clusters\n414 single-copy core genes\n3,699-genome phylogeny", "#F3F8F0")
add_box(axA, 0.268, 0.10, 0.225, 0.50, "Resistome",
        "73 AMR genes\n1,690 mecA+\n9 mecC+ (SCCmec XI)", "#F8F0F3")
add_box(axA, 0.521, 0.10, 0.225, 0.50, "Metabolism",
        "3,699 CarveMe GEMs\n3,225 non-pseudo tested\n2,410 filtered reactions", "#F0F5F8")
add_box(axA, 0.774, 0.10, 0.211, 0.50, "Typing and context",
        "3,470 ST; 3,133 CC\n3,377 spa\nhost, country, year", "#F7F4EE")

# Downward connectors from QC to the four data layers
for x in (0.13, 0.38, 0.63, 0.88):
    arrow(axA, (0.84, 0.695), (x, 0.605), color="#AAAAAA", lw=1.0)

# ---------------------------------------------------------------------------
# PANEL B — core-genome cladogram
# ---------------------------------------------------------------------------
axB = fig.add_subplot(gs[0:2, 2])
axB.axis("off")
panel_text(axB, "B", "Core-genome phylogenetic structure of 3,699 isolates", x=-0.04, y=1.045)
tree_trim = trim_white_tree(SRC / "figure1_panelB_tree_nolegend.png",
                            SRC / "figure1_panelB_tree_nolegend_trim.png")
tree_img = plt.imread(tree_trim)
axB_tree = axB.inset_axes([0.0, 0.075, 1.0, 0.915])
axB_tree.imshow(tree_img, aspect="equal")
axB_tree.axis("off")
tree_handles = [
    Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_MRSA,
           markersize=8, label=f"mecA+ (n={n_meca:,})"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_MECC,
           markersize=8, label=f"mecC+ / mecA− (n={n_mecc:,})"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_MSSA,
           markersize=8, label=f"neither (n={n_neither:,})"),
]
axB.legend(handles=tree_handles, loc="lower center", bbox_to_anchor=(0.5, 0.038),
           ncol=3, frameon=False, fontsize=10.2, handletextpad=0.2,
           columnspacing=0.7, borderpad=0.0)
axB.text(0.5, 0.003, "Cladogram; branch lengths ignored", transform=axB.transAxes,
         ha="center", va="bottom", fontsize=9.5, color="#555555")

# ---------------------------------------------------------------------------
# PANEL C — metabolic divergence
# ---------------------------------------------------------------------------
axC = fig.add_subplot(gs[1, 0])
panel_text(axC, "C", "MRSA–MSSA metabolic reaction repertoire divergence")
CAP = 20.0
for cat, color, alpha, z in [
    ("Not significant", "#C9C9C9", 0.55, 1),
    ("MSSA-enriched", COL_MSSA, 0.75, 2),
    ("MRSA-enriched", COL_MRSA, 0.75, 3),
]:
    sub = div[div.category == cat]
    y = np.minimum(sub.neglogq.values, CAP)
    axC.scatter(sub.diff_pct, y, s=10.5, color=color, alpha=alpha, edgecolors="none", zorder=z,
                label=f"{cat} (n={len(sub)})")
axC.axhline(-np.log10(0.05), color="#777777", lw=0.9, ls="--")
axC.axvline(0, color="#777777", lw=0.9, ls="--")
axC.set_xlabel("MRSA − MSSA difference in prevalence (percentage points)")
axC.set_ylabel("−log10 FDR-adjusted P value")
axC.set_xlim(-55, 78)
axC.set_ylim(0, CAP * 1.04)
n_cap = int((div.neglogq > CAP).sum())
axC.add_patch(FancyBboxPatch((0.77, 0.64), 0.22, 0.32, transform=axC.transAxes,
                             boxstyle="round,pad=0.01,rounding_size=0.015",
                             facecolor="white", edgecolor="#CCCCCC", alpha=0.95,
                             linewidth=0.8, zorder=5))
summary_lines = [
    ("3,225 tested", "#222222", 0.94, 10.4),
    (f"{len(div):,} filtered", "#222222", 0.86, 10.4),
    (f"{int((div.category=='MRSA-enriched').sum())} MRSA", COL_MRSA, 0.78, 10.6),
    (f"{int((div.category=='MSSA-enriched').sum())} MSSA", COL_MSSA, 0.70, 10.6),
]
for txt, color, yy, fs in summary_lines:
    axC.text(0.975, yy, txt, transform=axC.transAxes, ha="right", va="center",
             fontsize=fs, color=color, zorder=6)

# ---------------------------------------------------------------------------
# PANEL D — evolutionary signal of the canonical panel
# ---------------------------------------------------------------------------
axD = fig.add_subplot(gs[1, 1])
panel_text(axD, "D", "Phylogenetic signal of divergent metabolic reactions")
if dres is not None:
    for direction, color in [("MRSA-enriched", COL_MRSA), ("MSSA-enriched", COL_MSSA)]:
        sub = dres[dres.direction == direction]
        axD.scatter(sub.diff_pct, sub.D, s=52, color=color, alpha=0.85,
                    edgecolors="white", linewidths=0.3, zorder=3,
                    label=f"{direction} (n={len(sub)})")
    axD.axhline(0, color="#777777", lw=0.9, ls="--")
    axD.axhline(1, color="#BBBBBB", lw=0.9, ls=":")
    axD.axvline(0, color="#777777", lw=0.9, ls="--")
    axD.set_xlabel("MRSA − MSSA difference in prevalence (percentage points)")
    axD.set_ylabel("Fritz–Purvis D")
    axD.set_xlim(-38, 42)
    axD.set_ylim(-0.9, 1.1)
    axD.text(0.02, 0.97, "20+20 by |Δ prevalence|\namong FDR < 0.05",
             transform=axD.transAxes, ha="left", va="top", fontsize=9.4,
             color="#555555", bbox=dict(boxstyle="round,pad=0.2", facecolor="white",
                                        edgecolor="#CCCCCC", alpha=0.85))
    axD.legend(loc="upper right", frameon=False, fontsize=10.5, handletextpad=0.3,
               borderpad=0.1, labelspacing=0.2)
else:
    axD.text(0.5, 0.5, "D analysis running", ha="center", va="center",
             transform=axD.transAxes, fontsize=9, color="#777777")
    axD.axis("off")

# ---------------------------------------------------------------------------
# PANEL E — AMR gene phylogenetic signal
# ---------------------------------------------------------------------------
axE = fig.add_subplot(gs[2, 0])
panel_text(axE, "E", "Phylogenetic distribution of AMR genes (54/73)")
marker_style = {
    "clumped": ("o", COL_CLUMP, "clumped"),
    "near-Brownian": ("s", COL_NEAR, "near-Brownian"),
    "weak": ("D", COL_LOW, "weak"),
}
for sig_type, (marker, color, label) in marker_style.items():
    sub = h4[h4.signal == sig_type]
    axE.scatter(sub.prevalence_pct, sub.D, marker=marker, s=57, color=color, alpha=0.85,
                edgecolors="white", linewidths=0.3, zorder=3, label=f"{label} (n={len(sub)})")
axE.axhline(0, color="#777777", lw=0.9, ls="--")
axE.axhline(1, color="#BBBBBB", lw=0.9, ls=":")
for gene, dx, dy in [("mecA", -6, 8), ("tet(38)", -30, -14), ("mepA", -28, 8)]:
    row = h4[h4.gene == gene]
    if len(row):
        r = row.iloc[0]
        axE.annotate(gene, xy=(r.prevalence_pct, r.D), xytext=(dx, dy),
                     textcoords="offset points", fontsize=10.8, fontweight="bold",
                     color="#222222", arrowprops=dict(arrowstyle="-", lw=0.4, color="#777777"))
axE.set_xlabel("Genome prevalence (%)")
axE.set_ylabel("Fritz–Purvis D")
axE.set_xlim(-3, 105)
axE.set_ylim(-0.9, 1.35)
axE.text(0.02, 0.02, "54/73 genes with ≥10 carriers; 19 excluded (n<10)",
         transform=axE.transAxes, ha="left", va="bottom", fontsize=9.4, color="#555555")
axE.legend(loc="upper center", frameon=False, ncol=3, fontsize=10.5,
           handletextpad=0.3, columnspacing=1.0, borderpad=0.1)

# ---------------------------------------------------------------------------
# PANEL F — network size and predicted growth (two inset axes)
# ---------------------------------------------------------------------------
axF_parent = fig.add_subplot(gs[2, 1])
axF_parent.set_xlim(0, 1); axF_parent.set_ylim(0, 1); axF_parent.axis("off")
panel_text(axF_parent, "F", "Metabolic network size and predicted growth capacity")
axF1 = axF_parent.inset_axes([0.0, 0.03, 0.47, 0.91])
axF2 = axF_parent.inset_axes([0.53, 0.03, 0.47, 0.91])

groups = ["MRSA", "MSSA"]
data_box = [fdf.loc[fdf.group == g, "n_reactions"].dropna().values for g in groups]
bp = axF1.boxplot(data_box, patch_artist=True, widths=0.55, showfliers=False,
                  medianprops=dict(color="black", linewidth=1.3),
                  boxprops=dict(linewidth=0.9), whiskerprops=dict(linewidth=0.9),
                  capprops=dict(linewidth=0.9))
for patch, color in zip(bp["boxes"], [COL_MRSA, COL_MSSA]):
    patch.set_facecolor(color)
    patch.set_alpha(0.35)
axF1.set_xticklabels([f"MRSA\n(n={int((fdf.group=='MRSA').sum())})",
                      f"MSSA\n(n={int((fdf.group=='MSSA').sum())})"], fontsize=10.0)
axF1.set_ylabel("Reactions per model")
axF1.set_title("Network size", fontsize=11.2, loc="left")
med = [np.median(x) for x in data_box]
axF1.text(0.02, 0.97, f"median {med[0]:.0f} vs {med[1]:.0f}\nMWU P={p_net:.2g} (unadjusted)",
          transform=axF1.transAxes, ha="left", va="top", fontsize=9.0, color="#555555")

for grp, color in [("MRSA", COL_MRSA), ("MSSA", COL_MSSA)]:
    sub = fdf[fdf.group == grp]
    axF2.scatter(sub.growth, sub.growth_lactate, s=6, alpha=0.18, color=color,
                 edgecolors="none", label=grp, rasterized=True)
r = fdf[["growth", "growth_lactate"]].corr().iloc[0, 1]
lim = [min(fdf.growth.min(), fdf.growth_lactate.min()) * 0.98,
       max(fdf.growth.max(), fdf.growth_lactate.max()) * 1.02]
axF2.plot(lim, lim, color="#555555", lw=0.7, ls="--")
axF2.set_xlim(lim); axF2.set_ylim(lim)
axF2.set_xlabel("Predicted growth, glucose")
axF2.set_ylabel("Predicted growth, lactate")
axF2.set_title("Predicted growth", fontsize=11.2, loc="left")
axF2.text(0.03, 0.97, f"r = {r:.2f} (glucose vs lactate)\n3,699/3,699 optimal, all positive\n"
          f"MRSA vs MSSA growth: MWU P={p_growth:.1e}\ndashed line: y = x",
          transform=axF2.transAxes, ha="left", va="top", fontsize=9.0, color="#555555")
axF2.legend(loc="lower right", frameon=False, fontsize=9.2, markerscale=1.5,
            handletextpad=0.2)

# ---------------------------------------------------------------------------
# PANEL G — H1 mecA-proximal markers
# ---------------------------------------------------------------------------
axG = fig.add_subplot(gs[2, 2])
panel_text(axG, "G", "Genomic distribution of resistance markers relative to mecA")
labels = {
    "Tn554_ant9": "Tn554\nant(9)-Ia", "Tn554_ermA": "Tn554\nerm(A)",
    "pUB110_aadD1": "pUB110\naadD1", "Tn4001_aacA": "Tn4001\naacA-aphD",
    "pT181_tetL": "pT181\ntet(L)"
}
h1 = h1.set_index("marker").loc[list(labels)]
y = np.arange(len(h1))
height = 0.40
axG.barh(y + height / 2, h1.carrier_pct, height=height, color="#C9C9C9",
         edgecolor="white", label="carried anywhere in genome")
axG.barh(y - height / 2, h1.linked_pct, height=height, color=COL_LINK,
         edgecolor="white", label="same contig, ≤50 kb from mecA")
for i, (_, r) in enumerate(h1.iterrows()):
    axG.text(r.carrier_pct + 1.2, i + height / 2, f"{r.carrier_pct:.1f}%",
             va="center", ha="left", fontsize=9.4, color="#555555")
    axG.text(r.linked_pct + 1.2, i - height / 2, f"{r.linked_pct:.1f}%",
             va="center", ha="left", fontsize=9.4, color=COL_LINK)
axG.set_yticks(y)
axG.set_yticklabels([labels[m] for m in h1.index], fontsize=10.4)
axG.set_xlim(0, 46)
axG.set_xlabel("% of 1,690 mecA+ genomes")
axG.legend(loc="upper right", frameon=False, fontsize=9.7,
           handlelength=1.2, borderpad=0.1)

# ---------------------------------------------------------------------------
# PANEL H — H2 selection and H5 blaZ-loss (two inset axes)
# ---------------------------------------------------------------------------
axH_parent = fig.add_subplot(gs[3, 0])
axH_parent.set_xlim(0, 1); axH_parent.set_ylim(0, 1); axH_parent.axis("off")
panel_text(axH_parent, "H", "Evolutionary analysis of mecA and blaZ-negative MRSA")
axH1 = axH_parent.inset_axes([0.0, 0.03, 0.47, 0.89])
axH2 = axH_parent.inset_axes([0.55, 0.03, 0.45, 0.89])

h2_order = ["FEL negative (p<=0.1)", "FEL positive (p<=0.1)", "MEME episodic"]
h2v = [3, 0, 1]
axH1.barh(range(3), h2v, color=[COL_CLONE, "#BBBBBB", COL_WEAK], height=0.66)
axH1.set_yticks(range(3))
axH1.set_yticklabels(["FEL negative\n(p≤0.1)", "FEL positive\n(p≤0.1)", "MEME\nepisodic"], fontsize=10.4)
axH1.set_xlim(0, 4)
axH1.set_xlabel("Sites (of 279 codons)")
axH1.set_title("Episodic diversifying selection\nBUSTED p=5.4×10⁻⁴", fontsize=11.2, loc="left")

h5_order = ["5", "59", "unassigned", "228", "88", "22"]
h5v = [17, 12, 3, 2, 2, 2]
other = int(h5["ST"].astype(str).value_counts().sum() - sum(h5v))
axH2.barh(np.arange(len(h5_order))[::-1], h5v, color=COL_MRSA, height=0.66)
axH2.set_yticks(np.arange(len(h5_order))[::-1])
axH2.set_yticklabels(["ST5", "ST59", "unassigned", "ST228", "ST88", "ST22"], fontsize=10.4)
axH2.set_xlim(0, 20)
axH2.set_xlabel("Genomes")
axH2.set_title("MRSA without detected blaZ (n=45)", fontsize=11.2, loc="left")

# ---------------------------------------------------------------------------
# PANEL I — integrated model
# ---------------------------------------------------------------------------
axI = fig.add_subplot(gs[3, 1:3])
axI.set_xlim(0, 1); axI.set_ylim(0, 1); axI.axis("off")
panel_text(axI, "I", "Integrated mechanistic model of MRSA–MSSA metabolic divergence (hypothesis)")

# three mechanisms
add_box(axI, 0.015, 0.52, 0.30, 0.39, "Lineage-specific inheritance",
        "Core-genome phylogeny (414 genes)\nClonal expansion of successful lineages\n"
        "30/54 AMR genes phylogenetically clumped", "#EDF6EC",
        title_size=12.2, body_size=11.8)
add_box(axI, 0.35, 0.52, 0.30, 0.39, "Accessory-genome turnover",
        "SCCmec XI / mecC in 9 genomes\nSCCmec-proximal resistance markers\n"
        "73 AMR genes screened; 54 tested", "#F5EDF6",
        title_size=12.2, body_size=11.8)
add_box(axI, 0.685, 0.52, 0.30, 0.39, "Ecological / physiological selection",
        "3,699 CarveMe GEMs\nPredicted growth broadly conserved\n"
        "177 MRSA- vs 472 MSSA-enriched reactions", "#EBF2F7",
        title_size=12.2, body_size=11.8)

# central outcome
add_box(axI, 0.185, 0.23, 0.63, 0.20, "MRSA–MSSA metabolic divergence",
        "2,410 filtered reactions (3,225 non-pseudo tested)\n177 MRSA-enriched / 472 MSSA-enriched (FDR < 0.05)",
        "#FDF2E9", ec="#B2182B", title_size=12.2, body_size=11.8)
for x in (0.165, 0.50, 0.835):
    arrow(axI, (x, 0.515), (0.50, 0.435), color="#777777", lw=1.1)

# bottom interpretation
add_box(axI, 0.08, 0.03, 0.84, 0.15, "",
        "MRSA–MSSA metabolic divergence may emerge from the interaction of clonal population structure, "
        "accessory-genome variation, and ecological selection,\n"
        "rather than from methicillin-resistance status alone.",
        "#F7F7F7",
        title_size=10.2, body_size=10.8)

# interactions between mechanisms
arrow(axI, (0.31, 0.75), (0.35, 0.75), color="#999999", lw=1.0, style="<|-|>")
arrow(axI, (0.65, 0.75), (0.685, 0.75), color="#999999", lw=1.0, style="<|-|>")

# ---------------------------------------------------------------------------
# TITLE, EXPORT
# ---------------------------------------------------------------------------
fig.suptitle("Population-scale architecture of methicillin-resistance-associated metabolic divergence",
             fontsize=25, fontweight="bold", y=0.982)
fig.text(0.5, 0.962, "3,699 Staphylococcus aureus genomes  |  MRSA = mecA+ or mecC+  |  MSSA = neither",
         ha="center", va="top", fontsize=14.0, color="#555555")

out_png = MAIN / "Figure1_mechanistic_architecture.png"
out_pdf = PDF / "Figure1_mechanistic_architecture.pdf"
out_svg = SVG / "Figure1_mechanistic_architecture.svg"
fig.savefig(out_png, bbox_inches="tight", facecolor="white")
fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
fig.savefig(out_svg, bbox_inches="tight", facecolor="white")
print("saved", out_png)
print("saved", out_pdf)
print("saved", out_svg)
