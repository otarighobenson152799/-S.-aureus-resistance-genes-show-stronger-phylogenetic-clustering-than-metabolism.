#!/usr/bin/env python3
"""Figure 4 supplements S9 (mecA selection), S10 (proximity), S11 (blaZ-negative)."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT=Path("/home/benson/Documents/s_aureus_large_scale"); SRC=ROOT/"figures"/"source_data"; SUP=ROOT/"figures"/"supplementary"
PDF=ROOT/"figures"/"pdf"; SVG=ROOT/"figures"/"svg"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.labelsize":12,"axes.titlesize":14,
 "axes.titleweight":"bold","xtick.labelsize":11,"ytick.labelsize":11,"legend.fontsize":11,
 "axes.linewidth":1.8,"xtick.major.width":1.5,"ytick.major.width":1.5,"xtick.major.size":5,
 "ytick.major.size":5,"savefig.dpi":600,"figure.dpi":150})
COL_MRSA="#D55E00"; COL_MSSA="#0072B2"; COL_NEAR="#E69F00"; COL_LINK="#56B4E9"

def save(fig,stem):
    fig.savefig(SUP/f"{stem}.png",bbox_inches="tight",facecolor="white")
    fig.savefig(PDF/f"{stem}.pdf",bbox_inches="tight",facecolor="white")
    fig.savefig(SVG/f"{stem}.svg",bbox_inches="tight",facecolor="white")
    plt.close(fig); print("wrote",stem)

# S9
s=pd.read_csv(SRC/"figure4_panelC_h2_sites.csv")
fig=plt.figure(figsize=(14,8.5)); ax=fig.add_subplot(111)
ax.scatter(s.codon,s.FEL_neg_log10_p,s=28,color=COL_MSSA,alpha=.85,label="FEL negative (3 at p≤0.1; 0 at p≤0.05; 0 positive)",zorder=3)
ax.scatter(s.codon,s.MEME_neg_log10_p,s=28,color=COL_NEAR,alpha=.75,label="MEME episodic (1, codon 279; p=0.0345)",zorder=2)
ax.axhline(-np.log10(.1),color="#555555",lw=1.4,ls="--")
ax.text(282,-np.log10(.1)+.03,"p=0.1",ha="right",va="bottom",fontsize=11,fontweight="bold",color="#333333")
ax.annotate("Codon 279\n(p=0.0345)",xy=(279,s.MEME_neg_log10_p.iloc[-1]),xytext=(225,1.5),ha="right",va="center",
            fontsize=11,fontweight="bold",color="#111111",arrowprops=dict(arrowstyle="->",lw=1.0,color="#222222"))
ax.set_xlabel("mecA codon (279-codon gap-free alignment)"); ax.set_ylabel("−log10(P)")
ax.set_xlim(0,286); ax.set_ylim(0,1.75); ax.grid(True,linestyle=":",alpha=.35,color="#CCCCCC")
ax.legend(loc="upper left",frameon=True,facecolor="white",edgecolor="#CCCCCC",fontsize=9.5)
ax.text(0.02,0.72,"BUSTED p=5.4×10⁻⁴; GARD no recombination.\n99 alleles; 279 codons; 49 distinct; 10 parsimony-informative sites.",
        transform=ax.transAxes,ha="left",va="top",fontsize=10.5,color="#444444",
        bbox=dict(boxstyle="round,pad=.3",facecolor="white",edgecolor="#CCCCCC",alpha=.92))
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.set_title("Supplementary Figure S9. Exploratory codon-level selection in mecA",loc="left",pad=14)
save(fig,"FigureS9_mecA_selection")

# S10
h=pd.read_csv(SRC/"figure4_panelD_h1_linkage.csv")
labels={"Tn554_ant9":"Tn554\nant(9)-Ia","Tn554_ermA":"Tn554\nerm(A)","pUB110_aadD1":"pUB110\naadD1","Tn4001_aacA":"Tn4001\naacA-aphD","pT181_tetL":"pT181\ntet(L)"}
h=h.set_index("marker").loc[list(labels)]
fig=plt.figure(figsize=(14,8.5)); ax=fig.add_subplot(111); y=np.arange(len(h)); ht=.4
ax.barh(y+ht/2,h.carrier_pct,height=ht,color="#C9C9C9",edgecolor="white",label="carried anywhere in genome")
ax.barh(y-ht/2,h.linked_pct,height=ht,color=COL_LINK,edgecolor="white",label="same contig, ≤50 kb from mecA")
for i,(_,r) in enumerate(h.iterrows()):
    ax.text(r.carrier_pct+1.2,i+ht/2,f"{r.carrier_pct:.1f}%",va="center",ha="left",fontsize=11,color="#333333")
    ax.text(r.linked_pct+1.2,i-ht/2,f"{r.linked_pct:.1f}%",va="center",ha="left",fontsize=11,color="#333333")
ax.set_yticks(y); ax.set_yticklabels([labels[m] for m in h.index],fontsize=12)
ax.set_xlim(0,45); ax.set_xlabel("% of 1,690 mecA+ genomes")
ax.legend(loc="upper right",frameon=False,fontsize=10.5)
ax.text(0.01,0.02,"Any-marker linked: 559/1,690. Same contig, minimum interval ≤50 kb. Proximity proxy; not proof of physical linkage or co-selection.",
        transform=ax.transAxes,ha="left",va="bottom",fontsize=9.2,color="#444444")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.set_title("Supplementary Figure S10. Genomic proximity of resistance markers to mecA",loc="left",pad=14)
save(fig,"FigureS10_mecA_proximity")

# S11
m=pd.read_csv(SRC/"figure2_methicillin_determinant_metadata.csv").set_index("accession")
m["MRSA"]=m.mecA_detected|m.mecC_detected
tot=m[m.MRSA].mlst_st.fillna("unassigned").astype(str).replace("-","unassigned").value_counts()
h5=pd.read_csv(SRC/"figure4_panelE_h5_genomes.csv")
counts=h5.ST.astype(str).value_counts()
six=["5","59","unassigned","228","88","22"]
rows=[]
for st in six:
    rows.append({"ST":st,"H5":int(counts.get(st,0)),"totalMRSA":int(tot.get(st,0))})
other_h5=int(counts.sum()-sum(r["H5"] for r in rows)); other_tot=int(tot.sum()-sum(r["totalMRSA"] for r in rows))
rows.append({"ST":"7 other STs","H5":other_h5,"totalMRSA":other_tot})
d=pd.DataFrame(rows)
fig=plt.figure(figsize=(14,8.5)); ax=fig.add_subplot(111)
y=np.arange(len(d))[::-1]
ax.barh(y,d.H5,color=COL_MRSA,height=.62)
for yy,(_,r) in zip(y,d.iterrows()):
    ax.text(r.H5+.3,yy,f"{r.H5}/{r.totalMRSA}",va="center",ha="left",fontsize=11)
ax.set_yticks(y); ax.set_yticklabels(["ST"+x if x.isdigit() else x for x in d.ST],fontsize=12)
ax.set_xlabel("blaZ-negative MRSA genomes (n/total MRSA in ST)"); ax.set_xlim(0,20); ax.set_xticks([0,5,10,15,20])
ax.set_title("Supplementary Figure S11. Distribution of blaZ-negative MRSA across sequence types",loc="left",pad=14)
ax.text(0.01,0.02,"45/1,699 MRSA without detected blaZ (AMRFinderPlus and Bakta); H5∩H1(v2)=6; detection-negative, not confirmed loss. ccrA4/integrase labels are unresolved.",
        transform=ax.transAxes,ha="left",va="bottom",fontsize=9.2,color="#444444")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
save(fig,"FigureS11_blaZ_negative")
print("done")
