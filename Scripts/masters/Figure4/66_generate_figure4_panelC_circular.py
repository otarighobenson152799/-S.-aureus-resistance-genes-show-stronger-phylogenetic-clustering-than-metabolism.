#!/usr/bin/env python3
"""Circular Figure 4C using the actual 3,699-tip tree and solid rings."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
from Bio import Phylo

ROOT=Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5])); RES=ROOT/"results"; SRC=ROOT/"figures"/"source_data"; MAIN=ROOT/"figures"/"main"
tree=Phylo.read(str(RES/"veryfasttree_core414.nwk"),"newick")
for t in tree.get_terminals():
    m=re.match(r"((?:GC[AF]_\d+\.\d+))",t.name); t.name=m.group(1) if m else t.name
trees=[t.name for t in tree.get_terminals()]
ann=pd.read_csv(SRC/"figure4_tree_annotations.csv").set_index("genome").loc[trees]
N=len(trees)

# categories
cc_order=["CC8","CC5","CC45","CC30","CC1","CC15","CC398","CC22"]
cc=ann.CC.fillna("Unassigned").astype(str)
cc_display=np.where(cc.isin(cc_order),cc,np.where(cc=="Unassigned","Unassigned","Other CC"))
scc=ann.SCCmec_group.astype(str)
scc_map={"SCCmec_type_IV(2B)":"IV(2B)","SCCmec_type_II(2A)":"II(2A)","SCCmec_type_V(5C2&5)":"V(5C2&5)",
         "SCCmec_type_III(3A)":"III(3A)","SCCmec_type_I(1B)":"I(1B)","SCCmec_type_V(5C2)":"V(5C2)",
         "SCCmec_type_XI(8E)":"Other SCCmec","Other SCCmec":"Other SCCmec","Not Assigned":"Not assigned"}
scc_display=scc.map(lambda x: scc_map.get(x,x))
mec=ann.mec.astype(str).map({"mecA-positive":"mecA+","mecC-only":"mecC+","neither":"mec-negative"}).fillna("mec-negative")

CC_PALETTE={"CC8":"#0072B2","CC5":"#D55E00","CC45":"#009E73","CC30":"#CC79A7","CC1":"#56B4E9",
            "CC15":"#E69F00","CC398":"#CC79A7","CC22":"#E69F00","Other CC":"#A8A8A8","Unassigned":"#E6E6E6"}
# avoid duplicate hues between CC398/CC30 and CC22/CC15
CC_PALETTE.update({"CC398":"#882255","CC22":"#44AA99"})
SCC_PALETTE={"IV(2B)":"#0072B2","II(2A)":"#D55E00","V(5C2&5)":"#009E73","III(3A)":"#CC79A7",
             "I(1B)":"#56B4E9","V(5C2)":"#E69F00","Other SCCmec":"#332288","Not assigned":"#E6E6E6"}
MEC_PALETTE={"mecA+":"#D55E00","mecC+":"#CC79A7","mec-negative":"#0072B2"}
RXN_PRESENT="#009E73"; RXN_ABSENT="#F2F4F7"
# Note: SCC legend uses the 8 categories above; IV(2B&5) is in Other SCCmec in this annotation.

ring_names=["1. Clonal complex","2. mec status","3. SCCmec type","4. Acquired AMR","5. NOX","6. NADH10","7. MALLAC"]
n_rings=7
rgb=np.ones((N,n_rings,3),float)
amr_cmap=plt.get_cmap("viridis"); amr_norm=mcolors.Normalize(vmin=0,vmax=17)
for i in range(N):
    rgb[i,0]=mcolors.to_rgb(CC_PALETTE.get(cc_display[i],"#E6E6E6"))
    rgb[i,1]=mcolors.to_rgb(MEC_PALETTE.get(mec.iloc[i],"#0072B2"))
    rgb[i,2]=mcolors.to_rgb(SCC_PALETTE.get(scc_display.iloc[i],"#E6E6E6"))
    rgb[i,3]=amr_cmap(amr_norm(np.clip(ann.AMR_burden.iloc[i],0,17)))[:3]
    for j,col in enumerate(["NOX","NADH10","MALLAC"],start=4):
        rgb[i,j]=mcolors.to_rgb(RXN_PRESENT if ann[col].iloc[i] else RXN_ABSENT)

# circular tip angles with 22-degree gap at top
GAP=28.0
start=np.deg2rad(90-GAP/2); end=start-np.deg2rad(360-GAP)
theta_edges=np.linspace(start,end,N+1); theta_centers=0.5*(theta_edges[:-1]+theta_edges[1:])
tip_theta={name:theta_centers[i] for i,name in enumerate(trees)}
# tree radii (cladogram)
tip_r=0.55; root_r=0.04
def maxdepth(clade,d=0):
    return d if clade.is_terminal() else max(maxdepth(c,d+1) for c in clade.clades)
md=maxdepth(tree.root)
xr={}; tt={}
def build(clade,d):
    if clade.is_terminal():
        r=tip_r; th=tip_theta[clade.name]
    else:
        vals=[build(c,d+1) for c in clade.clades]
        th=float(np.mean([v[1] for v in vals])); r=root_r+(d/md)*(tip_r-root_r)
    xr[id(clade)]=r; tt[id(clade)]=th
    return r,th
build(tree.root,0)

fig=plt.figure(figsize=(18,13))
outer=GridSpec(1,2,figure=fig,width_ratios=[2.25,1.0],wspace=0.02,left=0.015,right=0.99,top=0.93,bottom=0.03)
ax=fig.add_subplot(outer[0,0],projection="polar")
ax.set_ylim(0,1.16); ax.axis("off")
ax.set_title("C   Core-genome phylogeny annotated with selected traits (n = 3,699 genomes)",loc="left",fontsize=15,fontweight="bold",pad=20)

# tree segments
for clade in tree.find_clades():
    for child in clade.clades:
        pr,pt=xr[id(clade)],tt[id(clade)]; cr,ct=xr[id(child)],tt[id(child)]
        ax.plot([ct,ct],[cr,pr],color="#2B2B2B",lw=0.18,alpha=.85,zorder=2)
        ths=np.linspace(pt,ct,max(2,int(abs(ct-pt)*80)))
        ax.plot(ths,np.full_like(ths,pr),color="#2B2B2B",lw=0.18,alpha=.85,zorder=2)

# rings
r_edges=np.linspace(0.57,1.0,n_rings+1); r_centers=0.5*(r_edges[:-1]+r_edges[1:])
Theta,R=np.meshgrid(theta_edges,r_edges)
ax.pcolormesh(Theta,R,np.transpose(rgb,(1,0,2)),shading="flat",antialiased=False,edgecolors="none",zorder=3)
# separators
th_full=np.linspace(start,end,800)
for rb in r_edges:
    ax.plot(th_full,np.full_like(th_full,rb),color="white",lw=.9,zorder=4)

# ring labels in top gap
for rc,name in zip(r_centers,ring_names):
    ax.text(np.deg2rad(90),rc,name,ha="center",va="center",fontsize=6.8,fontweight="bold",color="#111111",
            bbox=dict(boxstyle="round,pad=0.09",facecolor="white",edgecolor="#CCCCCC",lw=.4,alpha=.96),zorder=7)

# right-side legends: sequential and compact
leg=GridSpec(5,1,figure=fig,left=0.675,right=0.995,top=0.92,bottom=0.04,hspace=0.14,height_ratios=[1.15,0.55,1.05,0.65,0.55])
ax1=fig.add_subplot(leg[0]); ax2=fig.add_subplot(leg[1]); ax3=fig.add_subplot(leg[2]); ax4=fig.add_subplot(leg[3]); ax5=fig.add_subplot(leg[4])
for a in [ax1,ax2,ax3,ax4,ax5]: a.axis("off")
ax1.legend(handles=[mpatches.Patch(color=c,label=k) for k,c in CC_PALETTE.items()],loc="upper left",ncol=2,
           frameon=True,facecolor="white",edgecolor="#CCCCCC",title="Ring 1: Clonal complex (566 no CC)",title_fontsize=8.3,fontsize=7.6,handlelength=1.1,columnspacing=1.1)
ax2.legend(handles=[mpatches.Patch(color=c,label=k) for k,c in MEC_PALETTE.items()],loc="upper left",ncol=3,
           frameon=True,facecolor="white",edgecolor="#CCCCCC",title="Ring 2: mec status",title_fontsize=8.3,fontsize=7.6,handlelength=1.1,columnspacing=1.0)
ax3.legend(handles=[mpatches.Patch(color=c,label=k) for k,c in SCC_PALETTE.items()],loc="upper left",ncol=2,
           frameon=True,facecolor="white",edgecolor="#CCCCCC",title="Ring 3: SCCmec type (1,999 Not assigned)",title_fontsize=8.3,fontsize=7.6,handlelength=1.1,columnspacing=1.1)
# Ring 4 colorbar
ax4.text(0.0,0.88,"Ring 4: Additional acquired AMR genes (count)",transform=ax4.transAxes,fontsize=8.3,fontweight="bold",va="top")
cax=ax4.inset_axes([0.01,0.30,0.85,0.28]); sm=plt.cm.ScalarMappable(cmap=amr_cmap,norm=amr_norm); sm.set_array([])
cb=fig.colorbar(sm,cax=cax,orientation="horizontal"); cb.set_ticks([0,4,8,12,16]); cb.ax.tick_params(labelsize=7.6)
# Rings 5-7 reactions
ax5.legend(handles=[mpatches.Patch(color=RXN_PRESENT,label="Reaction present"),mpatches.Patch(facecolor=RXN_ABSENT,edgecolor="#CCCCCC",label="Reaction absent")],
           loc="upper left",ncol=2,frameon=True,facecolor="white",edgecolor="#CCCCCC",title="Rings 5–7: Metabolic reactions (NOX, NADH10, MALLAC)",title_fontsize=8.3,fontsize=7.6,handlelength=1.1,columnspacing=1.2)
out=MAIN/"Figure4C_phylogeny.png"
fig.savefig(out,bbox_inches="tight",facecolor="white",dpi=600)
fig.savefig(ROOT/"figures"/"svg"/"Figure4C_phylogeny.svg",bbox_inches="tight",facecolor="white")
print("saved",out)
