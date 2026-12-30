#!/usr/bin/env python3
"""
Generate a perfect circular phylogenetic tree using rectangular-to-polar mapping.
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
print("GENERATING PERFECT CIRCULAR PHYLOGENETIC TREE")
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

# 3. Assign coordinates (Rectangular layout logic)
leaf_to_idx = {id(l): i for i, l in enumerate(leaves)}

def assign_coords(node):
    if node.is_leaf():
        node.y_min = leaf_to_idx[id(node)]
        node.y_max = node.y_min
    else:
        for c in node.children:
            assign_coords(c)
        node.y_min = min(c.y_min for c in node.children)
        node.y_max = max(c.y_max for c in node.children)
    
    node.y_mid = (node.y_min + node.y_max) / 2.0
    node.x = node.get_distance(t)  # Branch length from root

assign_coords(t)

# Normalize x (radius) to 0-1
max_x = max(n.x for n in t.traverse())
if max_x == 0: max_x = 1
for n in t.traverse():
    n.x_norm = n.x / max_x

# Convert y (0 to N) to angles (0 to 2pi, starting from top)
def y_to_angle(y):
    return 2 * np.pi * y / N - np.pi/2

# 4. Plot using Polar Projection
print("3. Drawing circular tree...")
fig, ax = plt.subplots(figsize=(14, 14), subplot_kw={'projection': 'polar'})

def draw_node(node):
    if not node.is_root():
        # Draw radial branch (was horizontal line in rectangular)
        parent_x = node.up.x_norm
        node_x = node.x_norm
        angle = y_to_angle(node.y_mid)
        ax.plot([angle, angle], [parent_x, node_x], color='#CCCCCC', lw=0.5, zorder=1)
    
    if not node.is_leaf():
        # Draw arc connecting children (was vertical line in rectangular)
        r = node.x_norm
        start_a = y_to_angle(node.y_min)
        end_a = y_to_angle(node.y_max)
        
        # Generate points for the arc
        angles = np.linspace(start_a, end_a, 100)
        ax.plot(angles, np.full_like(angles, r), color='#CCCCCC', lw=0.5, zorder=1)
        
        for c in node.children:
            draw_node(c)
    else:
        # Draw colored tip
        acc = get_acc(node.name)
        is_mrsa = mrsa_dict.get(acc, 0) == 1
        color = "#B2182B" if is_mrsa else "#2166AC"
        angle = y_to_angle(node.y_mid)
        r = node.x_norm
        # Draw a short thick line at the tip
        ax.plot([angle, angle], [r, r + 0.02], color=color, lw=2.5, zorder=2)

draw_node(t)

# 5. Clean up and add legend
ax.set_ylim(0, 1.1)
ax.set_yticks([])
ax.set_xticks([])
ax.spines['polar'].set_visible(False)
ax.set_title("Phylogeny of 3,699 S. aureus Genomes", fontsize=16, fontweight='bold', pad=20)

legend = ax.legend(handles=[
    Patch(facecolor="#B2182B", label="MRSA (mecA+)"),
    Patch(facecolor="#2166AC", label="MSSA (mecA-)")
], loc='lower center', bbox_to_anchor=(0.5, -0.02), ncol=2, frameon=False, fontsize=12)

# 6. Save
plt.tight_layout()
plt.savefig("Manuscript/Figure_Phylogenetic_Tree_Circular.pdf", bbox_inches='tight', dpi=300)
plt.savefig("Manuscript/Figure_Phylogenetic_Tree_Circular.png", bbox_inches='tight', dpi=300)

print("\n✓ SUCCESS! Perfect circular tree saved to:")
print("  - Manuscript/Figure_Phylogenetic_Tree_Circular.pdf")
print("  - Manuscript/Figure_Phylogenetic_Tree_Circular.png")
