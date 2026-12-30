#!/usr/bin/env python3
"""Figure 4 — evolutionary signal and accessory-genome architecture."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
SRC = ROOT / "figures" / "source_data"; MAIN = ROOT / "figures" / "main"
PDF = ROOT / "figures" / "pdf"; SVG = ROOT / "figures" / "svg"
for d in (MAIN, PDF, SVG):
    d.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.5, "axes.labelsize": 10.0,
    "axes.titlesize": 11.0, "axes.titleweight": "bold",
    "xtick.labelsize": 9.0, "ytick.labelsize": 9.0, "legend.fontsize": 8.8,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "savefig.dpi": 600, "figure.dpi": 150,
})
COL_MRSA = "#D55E00"; COL_MSSA = "#0072B2"
COL_CLUMP = "#009E73"; COL_NEAR = "#E69F00"; COL_WEAK = "#999999"
COL_LINK = "#56B4E9"

h4a = pd.read_csv(SRC / "figure4_panelA_h4_amr.csv")
h4m = pd.read_csv(SRC / "figure4_panelB_h4_metabolic.csv")
h2s = pd.read_csv(SRC / "figure4_panelC_h2_sites.csv")
h1 = pd.read_csv(SRC / "figure4_panelD_h1_linkage.csv")
h5 = pd.read_csv(SRC / "figure4_panelE_h5_st.csv")


def panel_title(ax, letter, title):
    ax.text(-0.02, 1.05, letter, transform=ax.transAxes, fontsize=15, fontweight="bold",
            va="bottom", ha="left")
    ax.text(0.045, 1.044, title, transform=ax.transAxes, fontsize=10.5,
            fontweight="bold", va="bottom", ha="left")


fig = plt.figure(figsize=(14, 18))
gs = GridSpec(3, 2, figure=fig, left=0.10, right=0.985, top=0.91, bottom=0.055,
              hspace=0.48, wspace=0.32, height_ratios=[1.0, 1.0, 0.92])

# A — H4 AMR signal
axA = fig.add_subplot(gs[0, 0])
panel_title(axA, "A", "Phylogenetic signal of AMR genes")
styles = {"clumped": ("o", COL_CLUMP, "clumped"), "near-Brownian": ("s", COL_NEAR, "near-Brownian"),
          "weak": ("D", COL_WEAK, "weak")}
for sig, (marker, color, label) in styles.items():
    sub = h4a[h4a.signal == sig]
    axA.scatter(sub.prevalence_pct, sub.D, marker=marker, s=44, color=color, alpha=0.85,
                edgecolors="white", linewidths=0.3, label=f"{label} (n={len(sub)})", zorder=3)
axA.axhline(0, color="#777777", lw=0.9, ls="--")
axA.axhline(1, color="#BBBBBB", lw=0.9, ls=":")
for gene, dx, dy in [("mecA", -6, 8)]:
    row = h4a[h4a.gene == gene]
    if len(row):
        r = row.iloc[0]
        axA.annotate(gene, xy=(r.prevalence_pct, r.D), xytext=(dx, dy), textcoords="offset points",
                     fontsize=9.5, fontweight="bold", color="#222222",
                     arrowprops=dict(arrowstyle="-", lw=0.4, color="#777777"))
axA.set_xlabel("Genome prevalence (%)"); axA.set_ylabel("Fritz–Purvis D")
axA.set_xlim(-3, 105); axA.set_ylim(-0.9, 1.25)
axA.text(0.02, 0.02, "54 AMR genes attempted; 52 testable (mepA, tet(38) near-universal)",
         transform=axA.transAxes, ha="left", va="bottom", fontsize=8.4, color="#555555")
axA.legend(loc="upper center", frameon=False, ncol=2, fontsize=8.0, handletextpad=0.3,
           columnspacing=0.8, borderpad=0.1)
axA.spines["top"].set_visible(False); axA.spines["right"].set_visible(False)

# B — H4 metabolic signal
axB = fig.add_subplot(gs[0, 1])
panel_title(axB, "B", "Phylogenetic signal of differential metabolic reactions")
for direction, color in [("MRSA-enriched", COL_MRSA), ("MSSA-enriched", COL_MSSA)]:
    sub = h4m[h4m.direction == direction]
    axB.scatter(sub.diff_pct, sub.D, s=45, color=color, alpha=0.85,
                edgecolors="white", linewidths=0.3, label=f"{direction} (n={len(sub)})", zorder=3)
axB.axhline(0, color="#777777", lw=0.9, ls="--")
axB.axhline(1, color="#BBBBBB", lw=0.9, ls=":")
axB.axvline(0, color="#777777", lw=0.9, ls="--")
# annotate a few strong/interesting reactions
for name, dx, dy in [("NADH oxidase", 8, 8), ("NADH dehydrogenase (menaquinone-8 & 0 protons)", -10, -20)]:
    row = h4m[h4m.reaction_name == name]
    if len(row):
        r = row.iloc[0]
        axB.annotate(name.replace("NADH dehydrogenase (menaquinone-8 & 0 protons)", "NADH dehydrogenase\n(menaquinone-8)"),
                     xy=(r.diff_pct, r.D), xytext=(dx, dy), textcoords="offset points",
                     fontsize=7.4, color="#333333",
                     arrowprops=dict(arrowstyle="-", lw=0.3, color="#888888"))
axB.set_xlabel("MRSA − MSSA prevalence difference (percentage points)")
axB.set_ylabel("Fritz–Purvis D")
axB.set_xlim(-38, 42); axB.set_ylim(-0.9, 1.1)
axB.text(0.02, 0.97, "486 CC-adjusted reactions (476 testable); bands 44/52/380\nD is not an HGT statistic",
         transform=axB.transAxes, ha="left", va="top", fontsize=8.0, color="#555555",
         bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CCCCCC", alpha=0.9))
axB.legend(loc="upper right", frameon=False, fontsize=8.0, handletextpad=0.3, borderpad=0.1)
axB.spines["top"].set_visible(False); axB.spines["right"].set_visible(False)

# C — H2 selection site plot
axC = fig.add_subplot(gs[1, 0])
panel_title(axC, "C", "Episodic selection in mecA")
axC.scatter(h2s.codon, h2s.FEL_neg_log10_p, s=14, color=COL_MSSA, alpha=0.8,
            label="FEL negative (3 at p≤0.1; 0 at p≤0.05; 0 positive)", zorder=3)
axC.scatter(h2s.codon, h2s.MEME_neg_log10_p, s=14, color=COL_NEAR, alpha=0.65,
            label="MEME episodic (1, codon 279; p=0.0345)", zorder=2)
axC.axhline(-np.log10(0.1), color="#777777", lw=0.8, ls="--")
axC.text(0.99, -np.log10(0.1) + 0.03, "p=0.1", transform=axC.get_yaxis_transform(), ha="right", va="bottom", fontsize=7.5, color="#555555")
axC.set_xlabel("mecA codon (279-codon gap-free alignment)")
axC.set_ylabel("−log10(P)")
axC.set_xlim(0, 280); axC.set_ylim(0, 1.65)
axC.legend(loc="upper right", frameon=False, fontsize=8.0, handletextpad=0.3)
axC.spines["top"].set_visible(False); axC.spines["right"].set_visible(False)

# D — H1 linkage
axD = fig.add_subplot(gs[1, 1])
panel_title(axD, "D", "SCCmec-linked resistance markers")
labels = {"Tn554_ant9": "Tn554\nant(9)-Ia", "Tn554_ermA": "Tn554\nerm(A)",
          "pUB110_aadD1": "pUB110\naadD1", "Tn4001_aacA": "Tn4001\naacA-aphD",
          "pT181_tetL": "pT181\ntet(L)"}
h1 = h1.set_index("marker").loc[list(labels)]
y = np.arange(len(h1)); height = 0.40
axD.barh(y + height / 2, h1.carrier_pct, height=height, color="#C9C9C9", edgecolor="white",
         label="carried anywhere in genome")
axD.barh(y - height / 2, h1.linked_pct, height=height, color=COL_LINK, edgecolor="white",
         label="same contig, ≤50 kb from mecA")
for i, (_, r) in enumerate(h1.iterrows()):
    axD.text(r.carrier_pct + 1.0, i + height / 2, f"{r.carrier_pct:.1f}%", va="center", ha="left",
             fontsize=8.3, color="#555555")
    axD.text(r.linked_pct + 1.0, i - height / 2, f"{r.linked_pct:.1f}%", va="center", ha="left",
             fontsize=8.3, color=COL_LINK)
axD.set_yticks(y); axD.set_yticklabels([labels[m] for m in h1.index], fontsize=8.8)
axD.set_xlim(0, 45); axD.set_xlabel("% of 1,690 mecA+ genomes")
axD.legend(loc="upper right", frameon=False, fontsize=8.0, handlelength=1.2, borderpad=0.1)
axD.spines["top"].set_visible(False); axD.spines["right"].set_visible(False)

# E — H5 blaZ-negative MRSA
axE = fig.add_subplot(gs[2, :])
panel_title(axE, "E", "MRSA without detected blaZ")
h5 = h5.sort_values("genomes", ascending=True)
# show top six + other
top = h5.nlargest(6, "genomes").sort_values("genomes")
other_n = int(h5.genomes.sum() - top.genomes.sum())
show = pd.concat([top, pd.DataFrame([{"ST": "7 other STs", "genomes": other_n}])])
axE.barh(show.ST, show.genomes, color=COL_MRSA, height=0.62)
for i, (_, r) in enumerate(show.iterrows()):
    axE.text(r.genomes + 0.3, i, f"{int(r.genomes)}", va="center", ha="left", fontsize=8.5)
axE.set_xlabel("Genomes"); axE.set_ylabel("MLST sequence type")
axE.set_xlim(0, 20)
axE.set_title("45/1,699 MRSA with no blaZ detected by AMRFinderPlus and Bakta; H5 ∩ H1(v2) = 6. Detection-negative, not confirmed loss.",
             loc="left", fontsize=8.3, fontweight="normal", pad=6)
axE.spines["top"].set_visible(False); axE.spines["right"].set_visible(False)

fig.suptitle("Evolutionary signal and accessory-genome architecture of methicillin resistance in Staphylococcus aureus",
             fontsize=14.5, fontweight="bold", y=0.985)
fig.text(0.5, 0.955,
         "3,699 genomes  |  52/54 testable AMR genes  |  486 CC-adjusted metabolic reactions (476 testable)  |  559 SCCmec-linked  |  45 blaZ-negative MRSA",
         ha="center", va="top", fontsize=8.6, color="#555555")
out = MAIN / "Figure4_evolutionary_signal.png"
fig.savefig(out, bbox_inches="tight", facecolor="white")
fig.savefig(PDF / "Figure4_evolutionary_signal.pdf", bbox_inches="tight", facecolor="white")
fig.savefig(SVG / "Figure4_evolutionary_signal.svg", bbox_inches="tight", facecolor="white")
print("saved", out)
