#!/usr/bin/env python3
"""
Generate a proper circular phylogenetic tree with actual branching topology.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from ete3 import Tree
from matplotlib.patches import Arc, PathPatch
from matplotlib.path import Path
import re

def get_acc(name):
    m = re.search(r'(GC[AF]_\d+\.\d+)', str(name))
    return m.group(1) if m else str(name)

print("="*70)
print("GENERATING PROPER CIRCULAR PHYLOGENETIC TREE")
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

# 3. Assign leaf indices
leaf_to_idx = {id(l): i for i, l in enumerate(leaves)}

# 4. Calculate node properties (post-order traversal)
def calculate_node_properties(node):
    if node.is_leaf():
        node.leaf_idx = leaf_to_idx[id(node)]
        node.leaf_start = node.leaf_idx
        node.leaf_end = node.leaf_idx
        node.angle = 2 * np.pi * node.leaf_idx / N - np.pi/2  # Start from top
        node.radius = node.get_distance(t)
    else:
        for c in node.children:
            calculate_node_properties(c)
        node.leaf_start = min(c.leaf_start for c in node.children)
        node.leaf_end = max(c.leaf_end for c in node.children)
        node.leaf_idx = (node.leaf_start + node.leaf_end) / 2.0
        node.angle = 2 * np.pi * node.leaf_idx / N - np.pi/2
        node.radius = node.get_distance(t)

calculate_node_properties(t)

# Normalize radii
max_r = max(n.radius for n in t.traverse())
if max_r == 0: max_r = 1
for n in t.traverse():
    n.radius_norm = n.radius / max_r

# 5. Plot
print("3. Drawing circular tree...")
fig, ax = plt.subplots(figsize=(14, 14), subplot_kw={'projection': 'polar'})

def draw_tree(node):
    if not node.is_root():
        # Draw radial branch from parent to this node
        parent_r = node.up.radius_norm
        node_r = node.radius_norm
        angle = node.angle
        ax.plot([angle, angle], [parent_r, node_r], color='#CCCCCC', lw=0.3, zorder=1)
    
    if not node.is_leaf():
        # Draw arc connecting children
        r = node.radius_norm
        start_a = 2 * np.pi * node.leaf_start / N - np.pi/2
        end_a = 2 * np.pi * node.leaf_end / N - np.pi/2
        
        # Handle wrap-around
        if end_a - start_a > np.pi:
            # Draw two arcs
            ax.plot(np.linspace(start_a, np.pi, 100), np.full(100, r), color='#CCCCCC', lw=0.3, zorder=1)
            ax.plot(np.linspace(-np.pi, end_a, 100), np.full(100, r), color='#CCCCCC', lw=0.3, zorder=1)
        else:
            ax.plot(np.linspace(start_a, end_a, 100), np.full(100, r), color='#CCCCCC', lw=0.3, zorder=1)
        
        for c in node.children:
            draw_tree(c)
    else:
        # Draw colored tip
        acc = get_acc(node.name)
        is_mrsa = mrsa_dict.get(acc, 0) == 1
        color = "#B2182B" if is_mrsa else "#2166AC"
        angle = node.angle
        r = node.radius_norm
        # Draw a short thick line at the tip
        ax.plot([angle, angle], [r, r + 0.02], color=color, lw=2, zorder=2)

draw_tree(t)

# 6. Clean up
ax.set_ylim(0, 1.1)
ax.set_yticks([])
ax.set_xticks([])
ax.spines['polar'].set_visible(False)
ax.set_title("Phylogeny of 3,699 S. aureus Genomes", fontsize=16, fontweight='bold', pad=20)

from matplotlib.patches import Patch
legend = ax.legend(handles=[
    Patch(facecolor="#B2182B", label="MRSA (mecA+)"),
    Patch(facecolor="#2166AC", label="MSSA (mecA-)")
], loc='lower center', bbox_to_anchor=(0.5, -0.02), ncol=2, frameon=False, fontsize=12)

# 7. Save
plt.tight_layout()
plt.savefig("Manuscript/Figure_Phylogenetic_Tree_Circular.pdf", bbox_inches='tight', dpi=300)
plt.savefig("Manuscript/Figure_Phylogenetic_Tree_Circular.png", bbox_inches='tight', dpi=300)

print("\n✓ SUCCESS! Proper circular tree saved to:")
print("  - Manuscript/Figure_Phylogenetic_Tree_Circular.pdf")
print("  - Manuscript/Figure_Phylogenetic_Tree_Circular.png")
