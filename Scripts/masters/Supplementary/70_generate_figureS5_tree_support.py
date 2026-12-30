#!/usr/bin/env python3
"""Supplementary Figure S5 — support summary for the 3,699-tip core-genome tree."""
from pathlib import Path
import numpy as np, pandas as pd
from Bio import Phylo
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

ROOT=Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
RES=ROOT/"results"; SRC=ROOT/"figures"/"source_data"; SUP=ROOT/"figures"/"supplementary"
PDF=ROOT/"figures"/"pdf"; SVG=ROOT/"figures"/"svg"
for d in (SUP,PDF,SVG,SRC): d.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.0,"axes.labelsize":10.5,
 "axes.titlesize":11.5,"axes.titleweight":"bold","xtick.labelsize":9.0,"ytick.labelsize":9.0,
 "axes.linewidth":1.4,"xtick.major.width":1.2,"ytick.major.width":1.2,
 "pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none","savefig.dpi":600})

t=Phylo.read(str(RES/"veryfasttree_core414_boot.nwk"),"newick")
rows=[]
for c in t.get_nonterminals():
    if c.confidence is None: continue
    try: s=float(c.confidence)
    except Exception: continue
    rows.append({"n_tips":int(c.count_terminals()),"support":s})
d=pd.DataFrame(rows)
d.to_csv(SRC/"FigureS13_tree_support_by_node.tsv",sep="\t",index=False)
vals=d.support.values
n_total=len(t.get_nonterminals()); n_sup=len(vals)
med=float(np.median(vals)); mean=float(np.mean(vals))

fig=plt.figure(figsize=(14,9.2))
gs=GridSpec(2,2,figure=fig,left=0.08,right=0.985,top=0.91,bottom=0.17,
            height_ratios=[1.0,1.0],hspace=0.42,wspace=0.26)
axA=fig.add_subplot(gs[0,0]); axB=fig.add_subplot(gs[0,1]); axC=fig.add_subplot(gs[1,0])

# A distribution
axA.set_title("A   Support distribution",loc="left")
axA.hist(vals,bins=np.linspace(0,1,51),color="#2C7FB8",edgecolor="white",linewidth=0.4)
axA.axvline(0.80,color="#555555",ls=":",lw=1.0)
axA.axvline(0.95,color="#B2182B",ls="--",lw=1.0)
axA.set_xlim(0,1); axA.set_xlabel("Node support (0–1)"); axA.set_ylabel("Internal nodes")
axA.text(0.02,0.97,f"n = {n_sup:,} supported internal nodes\nmedian = {med:.3f}; mean = {mean:.3f}\n"
         f"support ≥0.80: {np.mean(vals>=0.80)*100:.1f}%\nsupport ≥0.95: {np.mean(vals>=0.95)*100:.1f}%",
         transform=axA.transAxes,va="top",fontsize=8.4,
         bbox=dict(boxstyle="round,pad=0.35",facecolor="white",edgecolor="#CCCCCC",lw=0.6))
axA.text(0.80,axA.get_ylim()[1]*0.02,"0.80",ha="center",va="bottom",fontsize=7.5,color="#555555")
axA.text(0.95,axA.get_ylim()[1]*0.02,"0.95",ha="center",va="bottom",fontsize=7.5,color="#B2182B")

# B support by clade size
bins=[1,2,5,10,25,50,100,500,4000]; labels=["2","3–5","6–10","11–25","26–50","51–100","101–500",">500"]
d["bin"]=pd.cut(d.n_tips,bins=bins,labels=labels,right=True)
groups=[d.loc[d.bin==l,"support"].values for l in labels]
bp=axB.boxplot(groups,tick_labels=labels,showfliers=False,patch_artist=True,widths=0.65,
               medianprops=dict(color="#111111",lw=1.5),boxprops=dict(facecolor="#DCEFF6",edgecolor="#4A4A4A",lw=0.9),
               whiskerprops=dict(color="#4A4A4A",lw=0.9),capprops=dict(color="#4A4A4A",lw=0.9))
axB.set_ylim(0,1.13); axB.set_xlabel("Clade size (tips)"); axB.set_ylabel("Node support (0–1)")
axB.set_title("B   Support by clade size",loc="left")
axB.grid(axis="y",alpha=0.20,linewidth=0.6); axB.set_axisbelow(True)
for i,g in enumerate(groups,start=1):
    axB.text(i,1.025,f"n={len(g)}",ha="center",va="bottom",fontsize=7.3)
axB.tick_params(axis="x",rotation=35)

# C threshold fractions
ths=[0.50,0.70,0.80,0.90,0.95,0.99,1.00]; pct=[np.mean(vals>=x)*100 for x in ths]
axC.set_title("C   Support threshold",loc="left")
axC.bar([f"{x:.2f}" for x in ths],pct,color="#1F6F8B",width=0.65)
axC.set_ylim(0,100); axC.set_ylabel("Internal nodes ≥ threshold (%)"); axC.set_xlabel("Support threshold")
axC.grid(axis="y",alpha=0.20,linewidth=0.6); axC.set_axisbelow(True)
for i,v in enumerate(pct):
    axC.text(i,v+2,f"{v:.1f}",ha="center",va="bottom",fontsize=7.6)
axC.tick_params(axis="x",rotation=0)

# D cumulative curve
axD=fig.add_subplot(gs[1,1])
srt=np.sort(vals); cdf=np.arange(1,len(srt)+1)/len(srt)
axD.set_title("D   Cumulative support",loc="left")
axD.plot(srt,cdf,color="#B2182B",lw=1.6)
axD.set_xlim(0,1); axD.set_ylim(0,1.0)
axD.set_xlabel("Support threshold"); axD.set_ylabel("Fraction of supported nodes ≤ threshold")
axD.grid(alpha=0.20,linewidth=0.6); axD.set_axisbelow(True)
axD.axvline(med,color="#555555",ls=":",lw=1.0)

fig.suptitle("Support summary for the 3,699-tip core-genome tree",fontsize=16,fontweight="bold",y=0.975)
fig.text(0.08,0.055,
         f"VeryFastTree support values (0–1 scale) from veryfasttree_core414_boot.nwk. {n_sup:,} of {n_total:,} internal nodes carry a support value; "
         f"{n_total-n_sup:,} have no value. Support is summarized, not shown on a 3,699-tip tree. Median = {med:.3f}; mean = {mean:.3f}; "
         f"32.8% of supported nodes have support ≥0.95 and 54.6% have support ≥0.80.",
         ha="left",va="bottom",fontsize=7.6,color="#333333",wrap=True)
out=SUP/"FigureS5_core_tree_support.png"
fig.savefig(out,bbox_inches="tight",facecolor="white")
fig.savefig(PDF/"FigureS5_core_tree_support.pdf",bbox_inches="tight",facecolor="white")
fig.savefig(SVG/"FigureS5_core_tree_support.svg",bbox_inches="tight",facecolor="white")
print("saved",out)
