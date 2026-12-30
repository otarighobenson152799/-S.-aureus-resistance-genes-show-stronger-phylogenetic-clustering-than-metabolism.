#!/usr/bin/env python3
"""Figure 1 v5 — refined 2-panel design + model, following the supplied layout."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
MAIN = ROOT / "figures" / "main"; PDF = ROOT / "figures" / "pdf"; SVG = ROOT / "figures" / "svg"
for d in (MAIN, PDF, SVG): d.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "figure.dpi": 300,
    "savefig.dpi": 600,
})
FILL_NEUTRAL="#F4F5F7"; EDGE_NEUTRAL="#8C939D"
FILL_GREEN="#E7F4EF"; EDGE_GREEN="#2E7D67"
FILL_PURPLE="#F2ECF6"; EDGE_PURPLE="#7A5195"
FILL_BLUE="#E6F1F8"; EDGE_BLUE="#1F6E9C"
FILL_SUMMARY="#F8F9FA"; EDGE_SUMMARY="#6C757D"


def draw_box(ax,x,y,w,h,title,body_lines,facecolor,edgecolor,title_size=9.5,body_size=8.8,line_spacing=1.35):
    ax.add_patch(mpatches.FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.008,rounding_size=0.015",
                 facecolor=facecolor,edgecolor=edgecolor,linewidth=1.1,zorder=2))
    cx=x+w/2.0
    if title:
        ax.text(cx,y+h*0.78,title,ha="center",va="center",fontsize=title_size,fontweight="bold",color="#111111",zorder=3)
        ax.text(cx,y+h*0.36,"\n".join(body_lines),ha="center",va="center",fontsize=body_size,color="#222222",linespacing=line_spacing,zorder=3)
    else:
        ax.text(cx,y+h*0.50,"\n".join(body_lines),ha="center",va="center",fontsize=body_size,style="italic",color="#222222",linespacing=line_spacing,zorder=3)


def draw_arrow(ax,x1,y1,x2,y2):
    ax.annotate("",xy=(x2,y2),xytext=(x1,y1),arrowprops=dict(arrowstyle="-|>,head_width=0.35,head_length=0.55",
                color="#555555",lw=1.1,shrinkA=0,shrinkB=0),zorder=4)


def add_panel_header(ax,letter,title,subtitle=None):
    y_base=0.945
    ax.text(0.005,y_base,letter,fontsize=13,fontweight="bold",va="baseline",ha="left",color="#000000")
    ax.text(0.032,y_base,title,fontsize=10.5,fontweight="bold",va="baseline",ha="left",color="#111111")
    if subtitle:
        ax.text(0.44,y_base,subtitle,fontsize=8.5,va="baseline",ha="left",color="#555555")


fig=plt.figure(figsize=(13.0,7.6))
fig.suptitle("Study design and integrated conceptual model of methicillin-resistance-associated metabolic divergence",
             fontsize=13.5,fontweight="bold",y=0.975)
ax_a=fig.add_axes([0.02,0.47,0.96,0.46]); ax_a.set_xlim(0,1); ax_a.set_ylim(0,1); ax_a.axis("off")
add_panel_header(ax_a,"A","Study design and genomic data integration",
                 subtitle="3,699 Staphylococcus aureus genomes  |  MRSA = mecA+ or mecC+  |  MSSA = neither  |  detailed results: Figures 2–5")
r1_y,r1_h=0.62,0.24; r1_w=0.285; x_r1=[0.035,0.3575,0.680]
draw_box(ax_a,x_r1[0],r1_y,r1_w,r1_h,"Source dataset",["SAURUS v0.2.2","3,807 complete genomes"],FILL_NEUTRAL,EDGE_NEUTRAL)
draw_box(ax_a,x_r1[1],r1_y,r1_w,r1_h,"Download and annotation",["3,801 retrieved","3,801 Bakta-annotated","6 not retrieved"],FILL_NEUTRAL,EDGE_NEUTRAL)
draw_box(ax_a,x_r1[2],r1_y,r1_w,r1_h,"Quality control",["3,699 passed CheckM2 (102 QC-failed)","≥95% complete, ≤5% contamination"],FILL_GREEN,EDGE_GREEN)
draw_arrow(ax_a,x_r1[0]+r1_w+0.010,r1_y+r1_h/2,x_r1[1]-0.010,r1_y+r1_h/2)
draw_arrow(ax_a,x_r1[1]+r1_w+0.010,r1_y+r1_h/2,x_r1[2]-0.010,r1_y+r1_h/2)
r2_y,r2_h=0.08,0.36; r2_w=0.212; x_r2=[0.035,0.274,0.513,0.752]
draw_box(ax_a,x_r2[0],r2_y,r2_w,r2_h,"Pangenome",["13,460 gene clusters","1,999 core clusters","414 single-copy core genes","3,699-genome phylogeny"],FILL_GREEN,EDGE_GREEN)
draw_box(ax_a,x_r2[1],r2_y,r2_w,r2_h,"Resistome",["73 AMR genes","1,690 mecA+","9 mecC+ (SCCmec XI)"],FILL_PURPLE,EDGE_PURPLE)
draw_box(ax_a,x_r2[2],r2_y,r2_w,r2_h,"Metabolism",["3,699 CarveMe GEMs","3,225 non-pseudo tested","2,410 filtered reactions"],FILL_BLUE,EDGE_BLUE)
draw_box(ax_a,x_r2[3],r2_y,r2_w,r2_h,"Typing and context",["3,470 ST; 3,133 CC","3,377 spa","host, country, year"],FILL_NEUTRAL,EDGE_NEUTRAL)
bus_y=0.53; qc_cx=x_r1[2]+r1_w/2.0
ax_a.plot([qc_cx,qc_cx],[r1_y-0.008,bus_y],color="#555555",lw=1.1)
ax_a.plot([x_r2[0]+r2_w/2.0,x_r2[3]+r2_w/2.0],[bus_y,bus_y],color="#555555",lw=1.1)
for x_mod in x_r2:
    mod_cx=x_mod+r2_w/2.0
    draw_arrow(ax_a,mod_cx,bus_y,mod_cx,r2_y+r2_h+0.010)

ax_b=fig.add_axes([0.02,0.02,0.96,0.43]); ax_b.set_xlim(0,1); ax_b.set_ylim(0,1); ax_b.axis("off")
add_panel_header(ax_b,"B","Integrated conceptual model of MRSA–MSSA metabolic divergence (hypothesis)")
b1_y,b1_h=0.56,0.30; b1_w=0.292; x_b1=[0.035,0.354,0.673]
draw_box(ax_b,x_b1[0],b1_y,b1_w,b1_h,"Lineage-specific inheritance",["Core-genome phylogeny (414 genes)","Clonal expansion of successful lineages","30/52 testable AMR genes phylogenetically clumped"],FILL_GREEN,EDGE_GREEN)
draw_box(ax_b,x_b1[1],b1_y,b1_w,b1_h,"Accessory-genome turnover",["SCCmec XI / mecC in 9 genomes","mecA-proximal resistance markers","73 AMR genes screened; 52 testable"],FILL_PURPLE,EDGE_PURPLE)
draw_box(ax_b,x_b1[2],b1_y,b1_w,b1_h,"Ecological / physiological selection",["3,699 CarveMe GEMs","Predicted growth broadly conserved","486 CC-adjusted reactions (125 MRSA / 361 MSSA)"],FILL_BLUE,EDGE_BLUE)
b2_x,b2_y,b2_w,b2_h=0.25,0.26,0.50,0.19
draw_box(ax_b,b2_x,b2_y,b2_w,b2_h,"MRSA–MSSA metabolic divergence",["2,410 filtered reactions (3,225 non-pseudo tested)","486 CC-adjusted (125 MRSA-enriched / 361 MSSA-enriched)"],FILL_SUMMARY,EDGE_SUMMARY,title_size=9.5,body_size=8.8)
conv_bus_y=0.505
ax_b.plot([x_b1[0]+b1_w/2.0,x_b1[2]+b1_w/2.0],[conv_bus_y,conv_bus_y],color="#555555",lw=1.1)
for x_drv in x_b1:
    drv_cx=x_drv+b1_w/2.0
    ax_b.plot([drv_cx,drv_cx],[b1_y-0.008,conv_bus_y],color="#555555",lw=1.1)
draw_arrow(ax_b,0.50,conv_bus_y,0.50,b2_y+b2_h+0.010)
b3_x,b3_y,b3_w,b3_h=0.12,0.03,0.76,0.14
draw_box(ax_b,b3_x,b3_y,b3_w,b3_h,None,["MRSA–MSSA metabolic divergence may emerge from the interaction of clonal population structure, accessory-genome variation,","and ecological selection, rather than from methicillin-resistance status alone."],FILL_SUMMARY,EDGE_NEUTRAL,body_size=8.8)
draw_arrow(ax_b,0.50,b2_y-0.008,0.50,b3_y+b3_h+0.010)
out=MAIN/"Figure1_mechanistic_architecture.png"
fig.savefig(out,bbox_inches="tight",facecolor="white")
fig.savefig(PDF/"Figure1_mechanistic_architecture.pdf",bbox_inches="tight",facecolor="white")
fig.savefig(SVG/"Figure1_mechanistic_architecture.svg",bbox_inches="tight",facecolor="white")
print("saved",out)
