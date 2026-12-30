#!/usr/bin/env python3
"""Supplementary Figure S4 — mecC genomic architecture and SCCmec XI association."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyArrow
from matplotlib.colors import ListedColormap
from matplotlib.gridspec import GridSpec

ROOT=Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
RES=ROOT/"results"; SRC=ROOT/"figures"/"source_data"; SUP=ROOT/"figures"/"supplementary"
PDF=ROOT/"figures"/"pdf"; SVG=ROOT/"figures"/"svg"
for d in (SUP,PDF,SVG,SRC): d.mkdir(parents=True,exist_ok=True)

plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.0,"axes.labelsize":10.5,
 "axes.titlesize":11.5,"axes.titleweight":"bold","xtick.labelsize":9.0,"ytick.labelsize":9.0,
 "axes.linewidth":1.4,"xtick.major.width":1.2,"ytick.major.width":1.2,
 "pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none","savefig.dpi":600})

meta=pd.read_csv(RES/"mecC_genomes"/"mecC_genomes.tsv",sep="\t")
meta=meta.sort_values(["mlst_st","accession"]).reset_index(drop=True)
ids=meta["genome"].tolist()
acc=meta["accession"].tolist()
st=meta["mlst_st"].astype(str).tolist()
prof=pd.read_csv(RES/"mecc_characterization"/"sccmec_typeXI_profile.tsv",sep="\t")
prof["acc"]=prof["genome"].str.split("_").str[:2].str.join("_")
prof=prof.set_index("acc").loc[acc].reset_index()
# short labels grouped by ST
counts={}
labels=[]
for a,s in zip(ids,st):
    counts[s]=counts.get(s,0)+1
    labels.append(f"ST{s}-{counts[s]}")
# canonical short labels for plot
short=[f"ST{s}" for s in st]
# for repeated ST append index
from collections import Counter
seen=Counter(); rowlabels=[]
for s in st:
    seen[s]+=1
    rowlabels.append(f"ST{s}-{seen[s]}" if sum(x==s for x in st)>1 else f"ST{s}")
# feature table for the 9 mecC genomes
feat=pd.read_csv(RES/"sccmec_automated"/"03_architecture"/"sccmec_associated_features.tsv",sep="\t")
feat["acc"]=feat["genome"].str.split("_").str[:2].str.join("_")
feat=feat[feat.acc.isin(acc)].copy()

ST_COL={"130":"#0072B2","425":"#D55E00","599":"#009E73","4307":"#CC79A7"}
GENE_COL={"mecC":"#D55E00","blaZ":"#0072B2","mecI":"#CC79A7"}
TRANS_COL="#9E9E9E"; OTHER_COL="#C9C9C9"
PRESENT="#009E73"; ABSENT="#E6E6E6"

# collect local features
local={}
for a in acc:
    d=feat[feat.acc==a].copy()
    m=d[d.gene=="mecC"]
    if m.empty: continue
    start=int(m.iloc[0]["start"])
    d["rel_start"]=(d["start"]-start)/1000.0
    d["rel_end"]=(d["end"]-start)/1000.0
    d=d[(d.rel_end>=-2.5)&(d.rel_start<=8.0)].sort_values("rel_start")
    local[a]=d
# source table for S12 context
local_rows=[]
for a,d in local.items():
    for _,r in d.iterrows():
        local_rows.append({"accession":a,"contig":r.contig,"start":r.start,"end":r.end,
                           "strand":r.strand,"locus_tag":r.locus_tag,"gene":r.gene,
                           "product":r.product,"rel_start_kb":r.rel_start,"rel_end_kb":r.rel_end})
pd.DataFrame(local_rows).to_csv(SRC/"FigureS12_mecc_local_features.csv",index=False)
prof.to_csv(SRC/"FigureS12_mecc_profile.csv",index=False)

fig=plt.figure(figsize=(14,9.6))
gs=GridSpec(2,2,figure=fig,left=0.10,right=0.985,top=0.92,bottom=0.24,
            height_ratios=[1.30,1.05],hspace=0.38,wspace=0.30)
axA=fig.add_subplot(gs[0,:]); axB=fig.add_subplot(gs[1,0]); axC=fig.add_subplot(gs[1,1])

# Panel A local context
axA.set_title("A   mecC local gene context",loc="left")
axA.set_xlim(-2.5,8.0); axA.set_ylim(-0.7,len(acc)-0.2)
axA.set_yticks(range(len(acc))); axA.set_yticklabels(rowlabels)
axA.set_xlabel("Position relative to mecC start (kb)")
axA.grid(axis="x",alpha=0.20,linewidth=0.6); axA.set_axisbelow(True)
for y,a in enumerate(acc):
    d=local.get(a, pd.DataFrame())
    for _,r in d.iterrows():
        s,e=float(r.rel_start),float(r.rel_end); gene=str(r.gene) if pd.notna(r.gene) else ""
        if gene in GENE_COL: c=GENE_COL[gene]
        elif "transposase" in str(r.product).lower() or str(r.gene)=="tnp": c=TRANS_COL
        else: c=OTHER_COL
        strand=str(r.strand)
        x1,x2=(s,e) if strand=="+" else (e,s)
        arr=FancyArrow(x1,y, x2-x1,0, width=0.30, head_width=0.58, head_length=0.14,
                       length_includes_head=True, color=c, edgecolor="none", zorder=3)
        axA.add_patch(arr)
        if gene in ("mecC","blaZ","mecI") and (abs(s)<0.15):
            axA.text((s+e)/2, y+0.45, gene, ha="center", va="bottom", fontsize=8.0,
                     fontweight="bold", color=c, zorder=4)
        if gene=="mecC" and abs((e-s)-1.275)<0.05:
            axA.text((s+e)/2, y-0.50, "mecC 424 aa", ha="center", va="top",
                     fontsize=7.2, color=c, style="italic", zorder=4)
# labels for blaZ/mecI outside arrows not just at zero
for y,a in enumerate(acc):
    d=local.get(a,pd.DataFrame())
    for g in ("blaZ","mecI"):
        rr=d[d.gene==g]
        if not rr.empty:
            r=rr.iloc[0]
            axA.text((r.rel_start+r.rel_end)/2, y+0.43, g, ha="center", va="bottom",
                     fontsize=7.5, color=GENE_COL[g], fontweight="bold", zorder=4)
# legend for local map
axA.legend(handles=[mpatches.Patch(color=GENE_COL["mecC"],label="mecC"),
                    mpatches.Patch(color=GENE_COL["blaZ"],label="blaZ"),
                    mpatches.Patch(color=GENE_COL["mecI"],label="mecI"),
                    mpatches.Patch(color=TRANS_COL,label="transposase")],
           loc="lower right",bbox_to_anchor=(1.0,1.01),ncol=4,frameon=False,fontsize=8.5,handlelength=1.0)

# Panel B SCCmec XI gene profile
profile=prof.set_index("acc").loc[acc]
cols=["ccrA","ccrB","mecC","mecR1","mecI","blaZ","arsC","arsB","arsR"]
mat=(profile[cols].replace({"Y":1,"-":0,"y":1,"-":0})).astype(int).values
axB.set_title("B   SCCmec XI gene profile",loc="left")
axB.imshow(mat,cmap=ListedColormap([ABSENT,PRESENT]),aspect="auto",vmin=0,vmax=1)
axB.set_xticks(range(len(cols))); axB.set_xticklabels(cols,rotation=45,ha="right")
axB.set_yticks(range(len(ids))); axB.set_yticklabels(rowlabels)
axB.set_xticks(np.arange(-.5,len(cols),1),minor=True); axB.set_yticks(np.arange(-.5,len(ids),1),minor=True)
axB.grid(which="minor",color="white",linewidth=2); axB.tick_params(which="minor",length=0)
axB.set_xlabel("Gene")

# Panel C MecC protein length
lengths=meta["mecC_protein_length_aa"].astype(int).values
colors=[ST_COL.get(s,"#777777") for s in st]
x=np.arange(len(meta))
axC.set_title("C   MecC protein length",loc="left")
axC.bar(x,lengths,color=colors,width=0.72,zorder=2)
axC.axhline(665,color="#555555",ls="--",lw=0.9,zorder=1)
axC.set_ylim(0,1200); axC.set_ylabel("MecC protein length (aa)")
axC.set_xticks(x); axC.set_xticklabels([f"ST{s}" for s in st],rotation=45,ha="right")
axC.grid(axis="y",alpha=0.20,linewidth=0.6); axC.set_axisbelow(True)
for i,l in enumerate(lengths):
    if l<665:
        axC.text(i,l+18,f"{l}",ha="center",va="bottom",fontsize=8.0,color="#B2182B",fontweight="bold")
# ST legend
axC.legend(handles=[mpatches.Patch(color=ST_COL[s],label=f"ST{s} (n={st.count(s)})") for s in ["130","425","599","4307"]],
           loc="upper right",frameon=True,facecolor="white",edgecolor="none",fontsize=8.0,handlelength=1.0)

# title and footnote
fig.suptitle("Supplementary Figure S4. mecC genomic architecture and SCCmec XI association in nine mecC-only genomes",
             fontsize=13,fontweight="bold",y=0.985)
fig.text(0.10,0.115,
         "All nine genomes are mecC-only (no mecA) and carry SCCmec XI(8E). Local maps show SCCmec-associated CDS within ~8 kb of mecC; arrows indicate strand. "
         "ccrA/ccrB and mecR1 were not detected in the available annotation. One genome (GCF_900635255.1) has a 1-bp deletion that splits mecC (424-aa C-terminal ORF). "
         "A 318-bp spacer sequence was extracted; the mecC2-like genome GCF_007185035.1 was excluded.",
         ha="left",va="bottom",fontsize=7.5,color="#333333",wrap=True)
out=SUP/"FigureS4_mecc_architecture.png"
fig.savefig(out,bbox_inches="tight",facecolor="white")
fig.savefig(PDF/"FigureS4_mecc_architecture.pdf",bbox_inches="tight",facecolor="white")
fig.savefig(SVG/"FigureS4_mecc_architecture.svg",bbox_inches="tight",facecolor="white")
print("saved",out)
