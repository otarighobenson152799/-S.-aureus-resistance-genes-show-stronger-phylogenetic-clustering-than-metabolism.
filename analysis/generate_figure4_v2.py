#!/usr/bin/env python3
"""
Figure 4 (v2): Phylogenetic Context of Metabolic Divergence
  A: Clade-collapsed circular tree + MRSA/MSSA outer ring
  B: Clade-collapsed circular tree + MRSA-enriched reaction ring (NOX)
  C: Metabolic clustermap (MRSA top / MSSA bottom)
  D: MecC vs MecA divergence bars
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch
from ete3 import Tree
import re

C_MRSA, C_MSSA = "#B2182B", "#2166AC"
COLLAPSE = 40          # clades with >= this many leaves become wedges
RING_R   = 1.04        # outer annotation ring radius

def get_acc(name):
    m = re.search(r'(GC[AF]_\d+\.\d+)', str(name))
    return m.group(1) if m else str(name)

print("Loading data...")
t = Tree("results/veryfasttree_core414.nwk", format=1)
leaves = t.get_leaves()
N = len(leaves)
amr_df = pd.read_csv('results/amrfinder_presence_absence_qc3699_bare.tsv', sep='\t', index_col=0)
mrsa_dict = amr_df['mecA'].to_dict()
rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
rxn_df.index = [get_acc(x) for x in rxn_df.index]
rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]
met_phylo = pd.read_csv('results/metabolic_reactions_phylo_signal_NAMED.tsv', sep='\t')

# ---- rectangular coords + log-compressed radius ----
leaf_order = {id(l): i for i, l in enumerate(leaves)}
def calc(node, x):
    if node.is_leaf():
        node.x, node.y = x, leaf_order[id(node)]
    else:
        for c in node.children:
            calc(c, x + (c.dist or 0))
        node.x = x
        ys = [c.y for c in node.children]
        node.y, node.ymin, node.ymax = (min(ys)+max(ys))/2, min(ys), max(ys)
calc(t, 0)

leaf_x = np.array([l.x for l in leaves])
clip = np.percentile(leaf_x[leaf_x>0], 99) if (leaf_x>0).any() else 1.0
def norm(x): return np.log1p(max(x,0)) / np.log1p(clip)   # compress spikes, spread internals
for n in t.traverse():
    n.xn = min(norm(n.x), 1.0)

def y2a(y): return 2*np.pi*y/N - np.pi/2

# leaf-level annotation arrays (in DFS order)
leaf_mrsa = np.array([1 if mrsa_dict.get(get_acc(l.name),0)==1 else 0 for l in leaves])
RXN = "meta_R_NOX"
leaf_rxn = np.array([int(rxn_df.at[get_acc(l.name), RXN]) if (get_acc(l.name) in rxn_df.index and RXN in rxn_df.columns) else 0 for l in leaves])

def draw_tree(ax, ring_vals, ring_cols):
    ax.set_ylim(0, 1.12); ax.set_yticks([]); ax.set_xticks([])
    ax.spines['polar'].set_visible(False)
    def rec(node):
        if not node.is_root():
            a = y2a(node.y)
            ax.plot([a, a], [node.up.xn, node.xn], color="#CFCFCF", lw=0.3, zorder=1)
        if not node.is_leaf():
            lc = len(node.get_leaves()) # FIXED: ete3 uses len(node.get_leaves())
            if lc >= COLLAPSE:
                a1, a2 = y2a(node.ymin), y2a(node.ymax)
                r0, r1 = node.up.xn, node.xn
                frac = leaf_mrsa[node.ymin:node.ymax+1].mean()
                col = (C_MRSA if frac>0.5 else C_MSSA)
                if a2 - a1 > np.pi:
                    for lo,hi in [(a1, np.pi), (-np.pi, a2)]:
                        an = np.linspace(lo, hi, 40)
                        ax.fill_between(an, r0, r1, color=col, alpha=0.35, lw=0, zorder=2)
                else:
                    an = np.linspace(a1, a2, 40)
                    ax.fill_between(an, r0, r1, color=col, alpha=0.35, lw=0, zorder=2)
                return   # stop: clade collapsed
            r = node.xn
            a1, a2 = y2a(node.ymin), y2a(node.ymax)
            if a2 - a1 > np.pi:
                for lo,hi in [(a1, np.pi), (-np.pi, a2)]:
                    ax.plot(np.linspace(lo,hi,30), np.full(30, r), color="#CFCFCF", lw=0.3)
            else:
                ax.plot(np.linspace(a1,a2,30), np.full(30, r), color="#CFCFCF", lw=0.3)
            for c in node.children: rec(c)
        else:
            a = y2a(node.y)
            ax.plot([a, a], [node.xn, node.xn+0.012], color="#CFCFCF", lw=0.4, zorder=2)
    rec(t)
    # continuous outer annotation ring (always visible)
    for i in range(N):
        a1, a2 = y2a(i), y2a(i+1)
        ax.plot([a1, a2], [RING_R, RING_R], color=ring_cols[ring_vals[i]], lw=3.0, zorder=3)

fig = plt.figure(figsize=(16, 16))
gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.10, hspace=0.22)

axA = fig.add_subplot(gs[0,0], projection='polar')
draw_tree(axA, leaf_mrsa, {0:C_MSSA, 1:C_MRSA})
axA.set_title("A. Phylogeny (clades collapsed) + MRSA/MSSA ring", fontsize=12, fontweight='bold', pad=24)
axA.legend(handles=[Patch(fc=C_MRSA,label='MRSA (mecA+)'), Patch(fc=C_MSSA,label='MSSA (mecA-)')],
           loc='lower center', bbox_to_anchor=(0.5,-0.06), ncol=2, frameon=False, fontsize=10)

axB = fig.add_subplot(gs[0,1], projection='polar')
draw_tree(axB, leaf_rxn, {0:"#E0E0E0", 1:"#E67E22"})
axB.set_title("B. Clade-collapsed tree + MRSA-enriched trait (NOX)", fontsize=12, fontweight='bold', pad=24)
axB.legend(handles=[Patch(fc="#E67E22",label='NOX present'), Patch(fc="#E0E0E0",label='absent')],
           loc='lower center', bbox_to_anchor=(0.5,-0.06), ncol=2, frameon=False, fontsize=10)

# ---- Panel C: clustermap ----
axC = fig.add_subplot(gs[1,0])
top_cl = met_phylo[met_phylo['signal_type']=='Clonal'].sort_values('D').head(5)['reaction'].tolist()
top_hg = met_phylo[met_phylo['signal_type']=='HGT-associated'].sort_values('D',ascending=False).head(5)['reaction'].tolist()
key = top_cl + top_hg
sub = rxn_df[key].copy()
common = sub.index.intersection(amr_df.index)
sub = sub.loc[common]
status = amr_df.loc[common,'mecA']
sub = sub.loc[status.sort_values(ascending=False).index]
names = [met_phylo[met_phylo['reaction']==r]['reaction_name'].values[0] for r in key]
names = [n[:16]+'…' if len(n)>16 else n for n in names]
im = axC.imshow(sub.values, aspect='auto', cmap='RdBu_r', vmin=0, vmax=1)
axC.set_xticks(range(len(names))); axC.set_xticklabels(names, rotation=55, ha='right', fontsize=8)
axC.set_yticks([]); axC.set_ylabel('Genomes (MRSA↑ / MSSA↓)', fontsize=10)
axC.set_title("C. Metabolic divergence heatmap", fontsize=12, fontweight='bold')
cb = fig.colorbar(im, ax=axC, fraction=0.046, pad=0.02)
cb.set_label('Reaction present', fontsize=9)

# ---- Panel D ----
axD = fig.add_subplot(gs[1,1])
mecc = pd.read_csv('results/mecc_vs_meca_metabolic_filtered_CORRECTED.tsv', sep='\t')
n_c = ((mecc['p_adjusted']<0.05)&(mecc['odds_ratio']>1)).sum()
n_a = ((mecc['p_adjusted']<0.05)&(mecc['odds_ratio']<1)).sum()
bars = axD.bar(['Enriched\nin MecC','Enriched\nin MecA'], [n_c, n_a],
               color=['#8E44AD', C_MRSA], edgecolor='black')
for b in bars:
    axD.text(b.get_x()+b.get_width()/2, b.get_height()+1, int(b.get_height()), ha='center', fontweight='bold')
axD.set_ylabel('Significant reactions (FDR<0.05)')
axD.set_title("D. MecC (n=9) vs MecA divergence", fontsize=12, fontweight='bold')
axD.set_ylim(0, max(n_c,n_a)*1.2)

plt.savefig("Manuscript/Figure4_Phylogenetic_Context.pdf", bbox_inches='tight', dpi=300)
plt.savefig("Manuscript/Figure4_Phylogenetic_Context.png", bbox_inches='tight', dpi=300)
print("✓ Saved Manuscript/Figure4_Phylogenetic_Context.pdf/.png")
