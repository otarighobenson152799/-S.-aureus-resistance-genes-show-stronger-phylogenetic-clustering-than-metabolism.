#!/usr/bin/env python3
"""Figure 1 v4 — study design + integrated mechanistic model (de-duplicated overview)."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.gridspec import GridSpec

ROOT=Path("/home/benson/Documents/s_aureus_large_scale"); MAIN=ROOT/"figures"/"main"; PDF=ROOT/"figures"/"pdf"; SVG=ROOT/"figures"/"svg"
for d in (MAIN,PDF,SVG): d.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":12.0,"axes.titlesize":13.0,
 "axes.titleweight":"bold","axes.linewidth":1.0,"pdf.fonttype":42,"ps.fonttype":42,
 "svg.fonttype":"none","savefig.dpi":600,"figure.dpi":150})


def panel_text(ax, letter, title, x=-0.06, y=1.055):
    ax.text(x,y,letter,transform=ax.transAxes,fontsize=20,fontweight="bold",va="bottom",ha="left",color="#111111")
    ax.text(x+0.045,y-0.005,title,transform=ax.transAxes,fontsize=13.5,fontweight="bold",va="bottom",ha="left",color="#111111")


def add_box(ax,x,y,w,h,title,body,fc,ec="#666666",title_size=12.1,body_size=11.0):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.006,rounding_size=0.016",
                 linewidth=1.0,edgecolor=ec,facecolor=fc,transform=ax.transData))
    ax.text(x+w/2,y+h-0.032,title,ha="center",va="top",fontsize=title_size,fontweight="bold",color="#111111")
    if body:
        ax.text(x+w/2,y+(h-0.055)/2,body,ha="center",va="center",fontsize=body_size,color="#202020",linespacing=1.15)


def arrow(ax,p1,p2,color="#555555",lw=1.1,style="-|>"):
    ax.annotate("",xy=p2,xytext=p1,arrowprops=dict(arrowstyle=style,color=color,lw=lw,shrinkA=2,shrinkB=2,mutation_scale=8))


fig=plt.figure(figsize=(24,12.5))
gs=GridSpec(2,1,figure=fig,left=0.04,right=0.975,top=0.91,bottom=0.035,hspace=0.22,height_ratios=[1,1])
# A study design
axA=fig.add_subplot(gs[0,0]); axA.set_xlim(0,1); axA.set_ylim(0,1); axA.axis("off")
panel_text(axA,"A","Study design and genomic data integration")
add_box(axA,0.015,0.70,0.285,0.26,"Source dataset","SAURUS v0.2.2\n3,807 complete genomes","#F2F2F2")
add_box(axA,0.355,0.70,0.285,0.26,"Download and annotation","3,801 retrieved\n3,801 Bakta-annotated\n6 not retrieved","#E8F1FA")
add_box(axA,0.695,0.70,0.290,0.26,"Quality control","3,699 passed CheckM2 (102 QC-failed)\n>=95% complete, <=5% contamination","#EAF5E9")
arrow(axA,(0.305,0.83),(0.350,0.83)); arrow(axA,(0.645,0.83),(0.690,0.83))
add_box(axA,0.015,0.10,0.225,0.50,"Pangenome","13,460 gene clusters\n1,999 core clusters\n414 single-copy core genes\n3,699-genome phylogeny","#F3F8F0")
add_box(axA,0.268,0.10,0.225,0.50,"Resistome","73 AMR genes\n1,690 mecA+\n9 mecC+ (SCCmec XI)","#F8F0F3")
add_box(axA,0.521,0.10,0.225,0.50,"Metabolism","3,699 CarveMe GEMs\n3,225 non-pseudo tested\n2,410 filtered reactions","#F0F5F8")
add_box(axA,0.774,0.10,0.211,0.50,"Typing and context","3,470 ST; 3,133 CC\n3,377 spa\nhost, country, year","#F7F4EE")
for x in (0.13,0.38,0.63,0.88): arrow(axA,(0.84,0.695),(x,0.605),color="#AAAAAA",lw=1.0)
# B integrated model
axB=fig.add_subplot(gs[1,0]); axB.set_xlim(0,1); axB.set_ylim(0,1); axB.axis("off")
panel_text(axB,"B","Integrated mechanistic model of MRSA–MSSA metabolic divergence (hypothesis)")
add_box(axB,0.015,0.52,0.30,0.39,"Lineage-specific inheritance","Core-genome phylogeny (414 genes)\nClonal expansion of successful lineages\n30/54 AMR genes phylogenetically clumped","#EDF6EC")
add_box(axB,0.35,0.52,0.30,0.39,"Accessory-genome turnover","SCCmec XI / mecC in 9 genomes\nSCCmec-proximal resistance markers\n73 AMR genes screened; 54 tested","#F5EDF6")
add_box(axB,0.685,0.52,0.30,0.39,"Ecological / physiological selection","3,699 CarveMe GEMs\nPredicted growth broadly conserved\n486 CC-adjusted reactions (125/361)","#EBF2F7")
add_box(axB,0.185,0.23,0.63,0.20,"MRSA–MSSA metabolic divergence","2,410 filtered reactions (3,225 non-pseudo tested)\n486 CC-adjusted (125 MRSA-enriched / 361 MSSA-enriched)","#FDF2E9",ec="#B2182B")
for x in (0.165,0.50,0.835): arrow(axB,(x,0.515),(0.50,0.435),color="#777777",lw=1.1)
add_box(axB,0.08,0.03,0.84,0.15,"","MRSA–MSSA metabolic divergence may emerge from the interaction of clonal population structure, accessory-genome variation, and ecological selection,\nrather than from methicillin-resistance status alone.","#F7F7F7")
arrow(axB,(0.31,0.75),(0.35,0.75),color="#999999",lw=1.0,style="<|-|>")
arrow(axB,(0.65,0.75),(0.685,0.75),color="#999999",lw=1.0,style="<|-|>")
fig.suptitle("Study design and integrated mechanistic model of methicillin-resistance-associated metabolic divergence",fontsize=24,fontweight="bold",y=0.975)
fig.text(0.5,0.945,"3,699 Staphylococcus aureus genomes  |  MRSA = mecA+ or mecC+  |  MSSA = neither  |  detailed results: Figures 2–5",ha="center",va="top",fontsize=13.5,color="#555555")
out=MAIN/"Figure1_mechanistic_architecture.png"
fig.savefig(out,bbox_inches="tight",facecolor="white")
fig.savefig(PDF/"Figure1_mechanistic_architecture.pdf",bbox_inches="tight",facecolor="white")
fig.savefig(SVG/"Figure1_mechanistic_architecture.svg",bbox_inches="tight",facecolor="white")
print("saved",out)
