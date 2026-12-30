#!/usr/bin/env python3
"""
Generate a proper circular phylogenetic tree using rectangular layout then transform to polar.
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
print("GENERATING FINAL CIRCULAR PHYLOGENETIC TREE")
print("="*70)

# 1. Parse tree
print("\n1. Parsing tree...")
t = Tree("results/veryfasttree_core414.nwk", format=1)
leaves = t.get_leaves()
N = len(leaves)
print(f"   Found {N} tips.")

# 2. Load MRSA/MSSA status
print("2. Loading MRSA/MSSA status...")
amr_df = pd.read_csv('results/amrfinder_presence_absence_qc3699_bare.tsv', sep='\t', index_col=0)
mrsa_dict = amr_df['mecA'].to_dict()

# 3. Calculate rectangular coordinates (x = branch length, y = leaf position)
print("3. Calculating layout...")
leaf_order = {id(l): i for i, l in enumerate(leaves)}

def calc_rect_coords(node, x_pos):
    """Calculate x (branch length) and y (leaf range) for each node."""
    if node.is_leaf():
        node.x = x_pos
        node.y_min = leaf_order[id(node)]
        node.y_max = node.y_min
    else:
        for c in node.children:
            calc_rect_coords(c, x_pos + c.dist)
        node.x = x_pos
        node.y_min = min(c.y_min for c in node.children)
        node.y_max = max(c.y_max for c in node.children)

calc_rect_coords(t, 0)

# Normalize x to 0-1
max_x = max(n.x for n in t.traverse())
if max_x == 0: max_x = 1
for n in t.traverse():
    n.x_norm = n.x / max_x

# 4. Convert to polar: x -> radius, y -> angle
def y_to_angle(y):
    """Convert y position (0 to N) to angle (0 to 2pi, starting from top)."""
    return 2 * np.pi * y / N - np.pi/2

# 5. Plot
print("4. Drawing tree...")
fig, ax = plt.subplots(figsize=(14, 14), subplot_kw={'projection': 'polar'})

def draw_node(node):
    """Draw a node and its children."""
    if not node.is_root():
        # Draw radial branch from parent to this node
        parent_r = node.up.x_norm
        node_r = node.x_norm
        angle = y_to_angle((node.y_min + node.y_max) / 2.0)
        ax.plot([angle, angle], [parent_r, node_r], color='#999999', lw=0.4, zorder=1)
    
    if not node.is_leaf():
        # Draw arc connecting children
        r = node.x_norm
        start_a = y_to_angle(node.y_min)
        end_a = y_to_angle(node.y_max)
        
        # Generate arc points
        if end_a - start_a > np.pi:
            # Handle wrap-around
            angles1 = np.linspace(start_a, np.pi, 50)
            angles2 = np.linspace(-np.pi, end_a, 50)
            ax.plot(angles1, np.full_like(angles1, r), color='#999999', lw=0.4, zorder=1)
            ax.plot(angles2, np.full_like(angles2, r), color='#999999', lw=0.4, zorder=1)
        else:
            angles = np.linspace(start_a, end_a, 100)
            ax.plot(angles, np.full_like(angles, r), color='#999999', lw=0.4, zorder=1)
        
        # Recurse to children
        for c in node.children:
            draw_node(c)
    else:
        # Draw colored tip
        acc = get_acc(node.name)
        is_mrsa = mrsa_dict.get(acc, 0) == 1
        color = "#B2182B" if is_mrsa else "#2166AC"
        angle = y_to_angle(node.y_min)
        r = node.x_norm
        # Draw tip marker
        ax.plot([angle, angle], [r, r + 0.02], color=color, lw=2.5, zorder=2)

draw_node(t)

# 6. Clean up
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

print("\n✓ SUCCESS! Tree saved to:")
print("  - Manuscript/Figure_Phylogenetic_Tree_Circular.pdf")
print("  - Manuscript/Figure_Phylogenetic_Tree_Circular.png")
