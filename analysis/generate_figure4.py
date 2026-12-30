#!/usr/bin/env python3
"""
Figure 4: Phylogenetic Context of Metabolic Divergence
  Panel A: Circular tree colored by MRSA/MSSA (outlier-robust radii)
  Panel B: Circular tree with Clonal vs HGT metabolic trait ring
  Panel C: Metabolic clustermap (MRSA top / MSSA bottom)
  Panel D: MecC vs MecA metabolic divergence summary
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch
from ete3 import Tree
import re

C_MRSA, C_MSSA = "#B2182B", "#2166AC"
C_CLONAL, C_HGT = "#2166AC", "#B2182B"

def get_acc(name):
    m = re.search(r'(GC[AF]_\d+\.\d+)', str(name))
    return m.group(1) if m else str(name)

print("="*70)
print("BUILDING FIGURE 4 (Panels A-D)")
print("="*70)

# ---- Load data ----
t = Tree("results/veryfasttree_core414.nwk", format=1)
leaves = t.get_leaves()
N = len(leaves)
amr_df = pd.read_csv('results/amrfinder_presence_absence_qc3699_bare.tsv', sep='\t', index_col=0)
mrsa_dict = amr_df['mecA'].to_dict()
met_phylo = pd.read_csv('results/metabolic_reactions_phylo_signal_NAMED.tsv', sep='\t')
rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
rxn_df.index = [get_acc(x) for x in rxn_df.index]
rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]

# ---- Robust radius normalization (FIX for collapsed tree) ----
leaf_order = {id(l): i for i, l in enumerate(leaves)}
def calc_rect(node, x):
    if node.is_leaf():
        node.x, node.y = x, leaf_order[id(node)]
    else:
        for c in node.children:
            calc_rect(c, x + (c.dist or 0))
        node.x = x
        ys = [c.y for c in node.children]
        node.y = (min(ys) + max(ys)) / 2.0
        node.ymin, node.ymax = min(ys), max(ys)
calc_rect(t, 0)

dists = np.array([n.x for n in t.traverse() if n.x > 0])
# Clip at 99th percentile so a few long branches don't crush the rest
clip = np.percentile(dists, 99) if len(dists) else 1.0
for n in t.traverse():
    n.xn = min(n.x / clip, 1.0)   # clamp outliers to the rim

def y2a(y): return 2*np.pi*y/N - np.pi/2

# ---- Panel A: tree colored MRSA/MSSA ----
def draw_tree(ax, color_mode):
    ax.set_ylim(0, 1.08); ax.set_yticks([]); ax.set_xticks([])
    ax.spines['polar'].set_visible(False)
    for node in t.traverse():
        if not node.is_root():
            a = y2a(node.y)
            ax.plot([a, a], [node.up.xn, node.xn], color="#BBBBBB", lw=0.3, zorder=1)
        if not node.is_leaf():
            r = node.xn
            sa, ea = y2a(node.ymin), y2a(node.ymax)
            if ea - sa > np.pi:
                ax.plot(np.linspace(sa, np.pi, 30), np.full(30, r), color="#BBBBBB", lw=0.3)
                ax.plot(np.linspace(-np.pi, ea, 30), np.full(30, r), color="#BBBBBB", lw=0.3)
            else:
                ax.plot(np.linspace(sa, ea, 30), np.full(30, r), color="#BBBBBB", lw=0.3)
        else:
            acc = get_acc(node.name); a = y2a(node.y); r = node.xn
            if color_mode == "mrsa":
                col = C_MRSA if mrsa_dict.get(acc,0)==1 else C_MSSA
                ax.plot([a,a],[r, r+0.015], color=col, lw=1.2, zorder=3)
            else:  # metabolic trait ring: clonal=blue, hgt=red if present
                # use presence of top clonal vs top hgt reaction
                present = 0
                if color_mode == "clonal" and "meta_R_RBTDG" in rxn_df.columns:
                    present = rxn_df.at[acc, "meta_R_RBTDG"] if acc in rxn_df.index else 0
                    col = C_CLONAL if present==1 else "#DDDDDD"
                else:
                    present = rxn_df.at[acc, "meta_R_KAT26"] if acc in rxn_df.index else 0
                    col = C_HGT if present==1 else "#DDDDDD"
                ax.plot([a,a],[r, r+0.015], color=col, lw=1.2, zorder=3)

fig = plt.figure(figsize=(16, 16))
gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.12, hspace=0.18)

axA = fig.add_subplot(gs[0,0], projection='polar')
draw_tree(axA, "mrsa")
axA.set_title("A. Phylogeny colored by MRSA/MSSA", fontsize=13, fontweight='bold', pad=22)
axA.legend(handles=[Patch(fc=C_MRSA,label='MRSA (mecA+)'), Patch(fc=C_MSSA,label='MSSA (mecA-)')],
           loc='lower center', bbox_to_anchor=(0.5,-0.08), ncol=2, frameon=False, fontsize=10)

axB = fig.add_subplot(gs[0,1], projection='polar')
draw_tree(axB, "clonal")
axB.set_title("B. Clonal trait (Ribitol dehydrogenase)", fontsize=13, fontweight='bold', pad=22)
axB.legend(handles=[Patch(fc=C_CLONAL,label='Present (clonal)'), Patch(fc="#DDDDDD",label='Absent')],
           loc='lower center', bbox_to_anchor=(0.5,-0.08), ncol=2, frameon=False, fontsize=10)

# ---- Panel C: clustermap (MRSA top / MSSA bottom) ----
axC = fig.add_subplot(gs[1,0])
top_clonal = met_phylo[met_phylo['signal_type']=='Clonal'].sort_values('D').head(5)['reaction'].tolist()
top_hgt = met_phylo[met_phylo['signal_type']=='HGT-associated'].sort_values('D',ascending=False).head(5)['reaction'].tolist()
key = top_clonal + top_hgt
sub = rxn_df[key].copy()
common = sub.index.intersection(amr_df.index)
sub = sub.loc[common]
status = amr_df.loc[common,'mecA']
sub = sub.loc[status.sort_values(ascending=False).index]
names = [met_phylo[met_phylo['reaction']==r]['reaction_name'].values[0] for r in key]
names = [n[:18]+'…' if len(n)>18 else n for n in names]
im = axC.imshow(sub.values, aspect='auto', cmap='RdBu_r', vmin=0, vmax=1)
axC.set_xticks(range(len(names))); axC.set_xticklabels(names, rotation=55, ha='right', fontsize=8)
axC.set_yticks([]); axC.set_ylabel('Genomes (MRSA↑ / MSSA↓)', fontsize=10)
axC.set_title("C. Metabolic divergence heatmap", fontsize=13, fontweight='bold')
plt.colorbar(im, ax=axC, fraction=0.046, pad=0.02, label='Reaction present')

# ---- Panel D: MecC vs MecA summary ----
axD = fig.add_subplot(gs[1,1])
mecc = pd.read_csv('results/mecc_vs_meca_metabolic_filtered.tsv', sep='\t')
n_mecc_enrich = ((mecc['p_adjusted']<0.05)&(mecc['odds_ratio']>1)).sum()
n_meca_enrich = ((mecc['p_adjusted']<0.05)&(mecc['odds_ratio']<1)).sum()
bars = axD.bar(['Enriched\nin MecC','Enriched\nin MecA'], [n_mecc_enrich, n_meca_enrich],
               color=['#8E44AD', C_MRSA], edgecolor='black')
for b in bars:
    axD.text(b.get_x()+b.get_width()/2, b.get_height()+1, int(b.get_height()),
             ha='center', fontweight='bold')
axD.set_ylabel('Significant reactions (FDR<0.05)')
axD.set_title("D. MecC (n=9) vs MecA metabolic divergence", fontsize=13, fontweight='bold')
axD.set_ylim(0, max(n_mecc_enrich, n_meca_enrich)*1.2)

plt.savefig("Manuscript/Figure4_Phylogenetic_Context.pdf", bbox_inches='tight', dpi=300)
plt.savefig("Manuscript/Figure4_Phylogenetic_Context.png", bbox_inches='tight', dpi=300)
print("\n✓ Figure 4 saved to Manuscript/Figure4_Phylogenetic_Context.pdf/.png")
