#!/usr/bin/env python3
"""Figure 4C: actual 3,699-tip tree with solid RGB tracks, headers and 2x2 legends."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
from matplotlib.collections import LineCollection
from matplotlib.gridspec import GridSpec
from Bio import Phylo

ROOT=Path("/home/benson/Documents/s_aureus_large_scale"); RES=ROOT/"results"; SRC=ROOT/"figures"/"source_data"; MAIN=ROOT/"figures"/"main"
tree=Phylo.read(str(RES/"veryfasttree_core414.nwk"),"newick")
for t in tree.get_terminals():
    t.name = t.name.split("_genomic")[0] if "_genomic" in t.name else t.name
# simplify to bare accessions
for t in tree.get_terminals():
    import re
    m=re.match(r"((?:GC[AF]_\d+\.\d+))",t.name); t.name=m.group(1) if m else t.name
tip_names=[t.name for t in tree.get_terminals()]
ann=pd.read_csv(SRC/"figure4_tree_annotations.csv").set_index("genome").loc[tip_names]
N=len(tip_names)
print("tips",N,"annotated",ann.shape)

# top categories for display
cc_order=["CC8","CC5","CC45","CC30","CC1","CC15"]
scc_order=["IV(2B)","II(2A)","V(5C2&5)","III(3A)","I(1B)","V(5C2)","Other SCCmec","Not assigned"]
cc=ann.CC.fillna("Unassigned").astype(str)
cc_display=np.where(cc.isin(cc_order),cc,np.where(cc=="Unassigned","Unassigned","Other CC"))
scc=ann.SCCmec_group.astype(str).str.replace("SCCmec_type_","",regex=False)
# normalize to tree categories
scc_map={"SCCmec_type_IV(2B)":"IV(2B)","SCCmec_type_II(2A)":"II(2A)","SCCmec_type_V(5C2&5)":"V(5C2&5)",
         "SCCmec_type_III(3A)":"III(3A)","SCCmec_type_I(1B)":"I(1B)","SCCmec_type_V(5C2)":"V(5C2)",
         "SCCmec_type_XI(8E)":"Other SCCmec","Other SCCmec":"Other SCCmec","Not Assigned":"Not assigned"}
scc_display=scc.map(lambda x: scc_map.get(x,x))
mec=ann.mec.astype(str).map({"mecA-positive":"mecA+","mecC-only":"mecC+","neither":"mec-"}).fillna("mec-")

CC_PALETTE={"CC8":"#0072B2","CC5":"#D55E00","CC45":"#009E73","CC30":"#CC79A7","CC1":"#56B4E9",
            "CC15":"#E69F00","Other CC":"#B0B0B0","Unassigned":"#EAEAEA"}
MEC_PALETTE={"mecA+":"#D55E00","mecC+":"#CC79A7","mec-":"#0072B2"}
SCC_PALETTE={"IV(2B)":"#0072B2","II(2A)":"#D55E00","V(5C2&5)":"#009E73","III(3A)":"#CC79A7",
             "I(1B)":"#56B4E9","V(5C2)":"#E69F00","Other SCCmec":"#332288","Not assigned":"#EAEAEA"}
RXN_PRESENT="#009E73"; RXN_ABSENT="#F4F5F7"

cols=["Clonal complex","mec status","SCCmec type","Acquired AMR","NOX","NADH10","MALLAC"]
n_tracks=len(cols)
rgb=np.ones((N,n_tracks,3),float)
amr_cmap=plt.get_cmap("viridis"); amr_norm=mcolors.Normalize(vmin=0,vmax=16)
for i in range(N):
    rgb[i,0]=mcolors.to_rgb(CC_PALETTE.get(cc_display[i],"#EAEAEA"))
    rgb[i,1]=mcolors.to_rgb(MEC_PALETTE.get(mec.iloc[i],"#0072B2"))
    rgb[i,2]=mcolors.to_rgb(SCC_PALETTE.get(scc_display.iloc[i],"#EAEAEA"))
    rgb[i,3]=amr_cmap(amr_norm(np.clip(ann.AMR_burden.iloc[i],0,16)))[:3]
    for j,col in enumerate(["NOX","NADH10","MALLAC"],start=4):
        rgb[i,j]=mcolors.to_rgb(RXN_PRESENT if ann[col].iloc[i] else RXN_ABSENT)

# tree segments (cladogram; tips aligned at max depth)
tip_y={t.name:i for i,t in enumerate(tree.get_terminals())}
def depth(clade,d=0):
    if clade.is_terminal(): return d
    return max([depth(c,d+1) for c in clade.clades])
maxd=depth(tree.root)
segments=[]; ypos={}
def walk(clade,d):
    if clade.is_terminal():
        y=tip_y[clade.name]; ypos[id(clade)]=y
        x=maxd
        return x,y
    xs=[]; ys=[]
    for c in clade.clades:
        x,y=walk(c,d+1); xs.append(x); ys.append(y)
    y=float(np.mean(ys)); x=float(d); ypos[id(clade)]=y
    return x,y
# recursively compute parent and add segments
def build(clade,d,parent=None):
    if clade.is_terminal():
        y=tip_y[clade.name]; x=maxd
    else:
        ys=[]; xs=[]
        for c in clade.clades:
            x,y=build(c,d+1,clade); xs.append(x); ys.append(y)
        y=float(np.mean(ys)); x=float(d)
    if parent is not None:
        # parent y from parent; we need parent coords; use stored after; second pass below
        pass
    ypos[id(clade)]=y; xpos[id(clade)]=x
    return x,y
xpos={}; ypos={}
def build2(clade,d):
    if clade.is_terminal():
        x=maxd; y=tip_y[clade.name]
    else:
        xy=[build2(c,d+1) for c in clade.clades]
        x=float(d); y=float(np.mean([q[1] for q in xy]))
    xpos[id(clade)]=x; ypos[id(clade)]=y
    return x,y
build2(tree.root,0)
for clade in tree.find_clades():
    for c in clade.clades:
        px,py=xpos[id(clade)],ypos[id(clade)]; cx,cy=xpos[id(c)],ypos[id(c)]
        segments.append([(px,py),(cx,py)]); segments.append([(cx,py),(cx,cy)])

fig=plt.figure(figsize=(18,18))
outer=GridSpec(2,1,figure=fig,left=0.045,right=0.985,top=0.91,bottom=0.035,hspace=0.10,height_ratios=[3.05,1.0])
top=outer[0].subgridspec(1,2,width_ratios=[1.15,1.0],wspace=0.008)
axT=fig.add_subplot(top[0,0]); axR=fig.add_subplot(top[0,1])
axT.add_collection(LineCollection(segments,colors="#333333",linewidths=0.18,antialiaseds=False))
axT.set_xlim(0,maxd*1.02); axT.set_ylim(-0.5,N-0.5); axT.axis("off")
axT.set_title("C   Core-genome phylogeny annotated with selected traits (n = 3,699 tips)",loc="left",fontsize=15,fontweight="bold",pad=18)
axR.imshow(rgb,aspect="auto",interpolation="nearest",origin="lower",extent=[0,n_tracks,0,N])
for x in np.arange(1,n_tracks,1): axR.axvline(x,color="white",lw=1.0,zorder=3)
axR.set_xlim(0,n_tracks); axR.set_ylim(0,N)
axR.set_yticks([]); axR.set_xticks(np.arange(n_tracks)+0.5)
axR.set_xticklabels(cols,rotation=42,ha="left",fontsize=9.5,fontweight="bold")
axR.xaxis.tick_top(); axR.tick_params(axis="x",length=0,pad=4)
for sp in ["left","right","bottom"]: axR.spines[sp].set_visible(False)
axR.spines["top"].set_linewidth(1.0)

# 2x2 legend grid
leg=GridSpec(2,2,figure=fig,left=0.045,right=0.985,bottom=0.02,top=0.245,hspace=0.45,wspace=0.18)
ax1=fig.add_subplot(leg[0,0]); ax2=fig.add_subplot(leg[1,0]); ax3=fig.add_subplot(leg[0,1]); ax4=fig.add_subplot(leg[1,1])
for a in [ax1,ax2,ax3,ax4]: a.axis("off")
ax1.legend(handles=[mpatches.Patch(color=c,label=k) for k,c in CC_PALETTE.items()],loc="center left",ncol=4,
           frameon=True,facecolor="white",edgecolor="#CCCCCC",title="Clonal complex (566 no CC)",title_fontsize=9,fontsize=8.2,handlelength=1.0,columnspacing=.8)
ax2.legend(handles=[mpatches.Patch(color=c,label=k) for k,c in SCC_PALETTE.items()],loc="center left",ncol=4,
           frameon=True,facecolor="white",edgecolor="#CCCCCC",title="SCCmec type (1,999 Not assigned)",title_fontsize=9,fontsize=8.2,handlelength=1.0,columnspacing=.8)
handles=[mpatches.Patch(color=c,label=k) for k,c in MEC_PALETTE.items()]+[
    mpatches.Patch(color=RXN_PRESENT,label="Reaction present"),mpatches.Patch(facecolor=RXN_ABSENT,edgecolor="#CCCCCC",label="Reaction absent")]
ax3.legend(handles=handles,loc="center left",ncol=2,frameon=True,facecolor="white",edgecolor="#CCCCCC",
           title="mec status & metabolic reactions",title_fontsize=9,fontsize=8.2,handlelength=1.0,columnspacing=.8)
cax=ax4.inset_axes([0.05,0.38,0.55,0.22]); sm=plt.cm.ScalarMappable(cmap=amr_cmap,norm=amr_norm); sm.set_array([])
cb=fig.colorbar(sm,cax=cax,orientation="horizontal"); cb.set_ticks([0,4,8,12,16]); cb.ax.tick_params(labelsize=8)
ax4.text(0.05,0.75,"Additional acquired AMR genes (count)",transform=ax4.transAxes,fontsize=9,fontweight="bold")

out=MAIN/"Figure4C_phylogeny.png"
fig.savefig(out,bbox_inches="tight",facecolor="white",dpi=600)
fig.savefig(ROOT/"figures"/"svg"/"Figure4C_phylogeny.svg",bbox_inches="tight",facecolor="white")
print("saved",out)
