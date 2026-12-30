#!/usr/bin/env python3
"""
Generate a proper circular phylogenetic tree showing actual branching topology.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from ete3 import Tree
from matplotlib.patches import Patch
import re

def get_acc(name):
    m = re.search(r'(GC[AF]_\d+\.\d+)', str(name))
    return m.group(1) if m else str(name)

print("="*70)
print("GENERATING REAL CIRCULAR PHYLOGENETIC TREE (Topology-Aware)")
print("="*70)

# 1. Parse tree
print("\n1. Parsing tree topology...")
t = Tree("results/veryfasttree_core414.nwk", format=1)
leaves = t.get_leaves()
N = len(leaves)
print(f"   Found {N} tips.")

# 2. Load MRSA/MSSA status
print("2. Loading MRSA/MSSA status...")
amr_df = pd.read_csv('results/amrfinder_presence_absence_qc3699_bare.tsv', sep='\t', index_col=0)
mrsa_dict = amr_df['mecA'].to_dict()

# 3. Assign leaf indices and angles
leaf_to_idx = {id(l): i for i, l in enumerate(leaves)}

def assign_leaf_indices(node):
    if node.is_leaf():
        node.leaf_idx = leaf_to_idx[id(node)]
    else:
        for c in node.children:
            assign_leaf_indices(c)
        node.leaf_start = min(c.leaf_idx for c in node.children)
        node.leaf_end = max(c.leaf_idx for c in node.children)

assign_leaf_indices(t)

def angle_from_idx(idx):
    # Start from top (-pi/2) and go counter-clockwise
    return 2 * np.pi * idx / N - np.pi/2

# 4. Assign radii (branch lengths)
max_dist = max(l.get_distance(t) for l in leaves)
if max_dist == 0:
    max_dist = max(len(l.get_path()) for l in leaves)

def assign_radii(node, current_r):
    node.r = current_r
    for c in node.children:
        bl = c.dist if c.dist else 0
        assign_radii(c, current_r + bl)

assign_radii(t, 0)
for n in t.traverse():
    n.r_norm = n.r / max_dist

# 5. Plot the tree
print("3. Drawing circular fan tree...")
fig, ax = plt.subplots(figsize=(14, 14), subplot_kw={'projection': 'polar'})

def draw_node(node):
    if not node.is_root():
        # Draw radial branch from parent to this node
        parent_r = node.up.r_norm
        node_r = node.r_norm
        mid_idx = (node.leaf_start + node.leaf_end) / 2
        mid_angle = angle_from_idx(mid_idx)
        ax.plot([mid_angle, mid_angle], [parent_r, node_r], color='#CCCCCC', lw=0.4, zorder=1)

    if node.is_leaf():
        # Draw colored tip
        angle = angle_from_idx(node.leaf_idx)
        acc = get_acc(node.name)
        is_mrsa = mrsa_dict.get(acc, 0) == 1
        color = "#B2182B" if is_mrsa else "#2166AC"
        # Draw a short thick line at the tip
        ax.plot([angle, angle], [node.r_norm, node.r_norm + 0.015], color=color, lw=2.5, zorder=2)
    else:
        # Draw arc for this clade
        start_a = angle_from_idx(node.leaf_start)
        end_a = angle_from_idx(node.leaf_end)
        
        # Handle wrap-around at the -pi/pi boundary
        if end_a - start_a > np.pi:
            ax.plot(np.linspace(start_a, np.pi, 50), np.full(50, node.r_norm), color='#CCCCCC', lw=0.4, zorder=1)
            ax.plot(np.linspace(-np.pi, end_a, 50), np.full(50, node.r_norm), color='#CCCCCC', lw=0.4, zorder=1)
        else:
            ax.plot(np.linspace(start_a, end_a, 50), np.full(50, node.r_norm), color='#CCCCCC', lw=0.4, zorder=1)
        
        for c in node.children:
            draw_node(c)

draw_node(t)

# 6. Clean up and add legend
ax.set_ylim(0, 1.15)
ax.set_yticks([])
ax.set_xticks([])
ax.spines['polar'].set_visible(False)
ax.set_title("Phylogeny of 3,699 S. aureus Genomes", fontsize=16, fontweight='bold', pad=20)

legend = ax.legend(handles=[
    Patch(facecolor="#B2182B", label="MRSA (mecA+)"),
    Patch(facecolor="#2166AC", label="MSSA (mecA-)")
], loc='lower center', bbox_to_anchor=(0.5, -0.02), ncol=2, frameon=False, fontsize=12)

# 7. Save
plt.tight_layout()
plt.savefig("Manuscript/Figure_Phylogenetic_Tree_Circular.pdf", bbox_inches='tight', dpi=300)
plt.savefig("Manuscript/Figure_Phylogenetic_Tree_Circular.png", bbox_inches='tight', dpi=300)

print("\n✓ SUCCESS! Real circular tree saved to:")
print("  - Manuscript/Figure_Phylogenetic_Tree_Circular.pdf")
print("  - Manuscript/Figure_Phylogenetic_Tree_Circular.png")
