#!/usr/bin/env python3
"""Revised Figure 4 main: phylogenetic structure A/B + annotated core-genome tree C."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from PIL import Image

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
SRC = ROOT/"figures"/"source_data"; MAIN = ROOT/"figures"/"main"; PDF = ROOT/"figures"/"pdf"; SVG = ROOT/"figures"/"svg"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 12, "axes.labelsize": 13,
    "axes.titlesize": 14, "axes.titleweight": "bold", "xtick.labelsize": 12,
    "ytick.labelsize": 12, "legend.fontsize": 12, "axes.linewidth": 2.0,
    "xtick.major.width": 1.6, "ytick.major.width": 1.6, "xtick.major.size": 5.5,
    "ytick.major.size": 5.5, "pdf.fonttype": 42, "ps.fonttype": 42,
    "svg.fonttype": "none", "savefig.dpi": 600, "figure.dpi": 150,
})
COL_MRSA="#D55E00"; COL_MSSA="#0072B2"; COL_CLUMP="#009E73"; COL_NEAR="#E69F00"; COL_WEAK="#8C8C8C"
h4a=pd.read_csv(SRC/"figure4_panelA_h4_amr.csv"); h4m=pd.read_csv(SRC/"figure4_panelB_h4_metabolic.csv")


def ptitle(ax, letter, title):
    ax.text(-0.09, 1.08, letter, transform=ax.transAxes, fontsize=18, fontweight="bold", va="baseline", ha="left")
    ax.text(-0.04, 1.08, title, transform=ax.transAxes, fontsize=14, fontweight="bold", va="baseline", ha="left")


fig=plt.figure(figsize=(18, 27))
outer=GridSpec(2,1, figure=fig, left=0.08, right=0.98, top=0.89, bottom=0.025, hspace=0.08, height_ratios=[1.0, 2.15])
top=outer[0].subgridspec(1,2,wspace=0.28)

# A
axA=fig.add_subplot(top[0,0])
ptitle(axA,"A","Phylogenetic signal of AMR genes")
# categories by D; display intermediate for 0<=D<0.5
styles={"clumped":("o",COL_CLUMP,"clumped (D<0; n=30)"),
        "near-Brownian":("s",COL_NEAR,"intermediate (0≤D<0.5; n=21)"),
        "weak":("D",COL_WEAK,"weak (D≥0.5; n=1)")}
for sig,(marker,color,label) in styles.items():
    sub=h4a[h4a.signal==sig]
    axA.scatter(sub.prevalence_pct, sub.D, marker=marker, s=85, color=color, alpha=0.86,
                edgecolors="white", linewidths=0.4, label=label, zorder=3)
axA.axhline(0,color="#555555",lw=1.3,ls="--")
axA.axhline(1,color="#AAAAAA",lw=1.1,ls=":")
for gene,dx,dy in [("mecA",-20,18)]:
    row=h4a[h4a.gene==gene]
    if len(row):
        r=row.iloc[0]
        axA.annotate(gene,xy=(r.prevalence_pct,r.D),xytext=(dx,dy),textcoords="offset points",
                     fontsize=12,fontweight="bold",color="#111111",
                     arrowprops=dict(arrowstyle="-",lw=0.6,color="#666666"))
axA.set_xlabel("Genome prevalence (%)"); axA.set_ylabel("Fritz–Purvis D")
axA.set_xlim(-3,106); axA.set_ylim(-0.92,1.32)
axA.grid(True,linestyle=":",alpha=0.35,color="#CCCCCC")
axA.legend(loc="upper center",frameon=True,facecolor="white",edgecolor="#CCCCCC",ncol=2,columnspacing=0.8)
axA.spines["top"].set_visible(False); axA.spines["right"].set_visible(False)

# B
axB=fig.add_subplot(top[0,1])
ptitle(axB,"B","Phylogenetic signal of differential metabolic reactions")
for direction,color in [("MRSA-enriched",COL_MRSA),("MSSA-enriched",COL_MSSA)]:
    sub=h4m[h4m.direction==direction]
    axB.scatter(sub.diff_pct,sub.D,s=85,color=color,alpha=0.86,edgecolors="white",linewidths=0.4,
                label=f"{direction} (n={len(sub)})",zorder=3)
axB.axhline(0,color="#555555",lw=1.3,ls="--")
axB.axhline(1,color="#AAAAAA",lw=1.1,ls=":")
axB.axvline(0,color="#555555",lw=1.3,ls="--")
for name,dx,dy in [("NADH oxidase",-8,22),("NADH dehydrogenase (menaquinone-8 & 0 protons)",-8,-35)]:
    row=h4m[h4m.reaction_name==name]
    if len(row):
        r=row.iloc[0]
        axB.annotate(name.replace("NADH dehydrogenase (menaquinone-8 & 0 protons)","NADH dehydrogenase\n(menaquinone-8)"),
                     xy=(r.diff_pct,r.D),xytext=(dx,dy),textcoords="offset points",fontsize=10.5,
                     color="#222222",arrowprops=dict(arrowstyle="-",lw=0.6,color="#777777"))
axB.set_xlabel("MRSA − MSSA prevalence difference (percentage points)")
axB.set_ylabel("Fritz–Purvis D")
axB.set_xlim(-40,46); axB.set_ylim(-0.95,1.34)
axB.grid(True,linestyle=":",alpha=0.35,color="#CCCCCC")
axB.legend(loc="upper right",frameon=True,facecolor="white",edgecolor="#CCCCCC")
axB.text(0.02,0.97,
         "476/486 testable (10 <10 carriers)\n44 clumped | 52 intermed. | 380 weak\nCMH OR by CC; D is not HGT",
         transform=axB.transAxes,ha="left",va="top",fontsize=8.2,color="#444444",
         bbox=dict(boxstyle="round,pad=0.25",facecolor="white",edgecolor="none",alpha=0.85))
axB.spines["top"].set_visible(False); axB.spines["right"].set_visible(False)

# C: tree image
axC=fig.add_subplot(outer[1])
img=Image.open(MAIN/"Figure4C_phylogeny.png")
axC.imshow(img); axC.axis("off")

fig.suptitle("Phylogenetic structure of antimicrobial resistance and metabolic traits in Staphylococcus aureus",
             fontsize=19,fontweight="bold",y=0.978)
fig.text(0.5,0.955,
         "3,699 genomes  |  52/54 testable AMR genes (mepA, tet(38) near-universal)  |  486 CC-adjusted metabolic reactions (476 testable)  |  3,699-tip core-genome tree",
         ha="center",va="top",fontsize=11.5,color="#555555")
out=MAIN/"Figure4_phylogenetic_structure.png"
fig.savefig(out,bbox_inches="tight",facecolor="white")
fig.savefig(PDF/"Figure4_phylogenetic_structure.pdf",bbox_inches="tight",facecolor="white")
fig.savefig(SVG/"Figure4_phylogenetic_structure.svg",bbox_inches="tight",facecolor="white")
print("saved",out)
