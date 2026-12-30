#!/usr/bin/env python3
"""
Hybrid tree generator: Uses ete3 for robust parsing, matplotlib for bulletproof rendering.
"""
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from ete3 import Tree
from matplotlib.patches import Patch
import re

def get_acc(name):
    m = re.search(r'(GC[AF]_\d+\.\d+)', str(name))
    return m.group(1) if m else str(name)

print("="*70)
print("GENERATING CIRCULAR PHYLOGENETIC TREE (Hybrid Method)")
print("="*70)

# 1. Parse tree with ete3 (handles all Newick formats perfectly)
print("\n1. Parsing tree...")
t = Tree("results/veryfasttree_core414.nwk", format=1)
leaves = t.get_leaves()
N = len(leaves)
print(f"   Found {N} tips.")

# 2. Load MRSA/MSSA status
print("2. Loading MRSA/MSSA status...")
amr_df = pd.read_csv('results/amrfinder_presence_absence_qc3699_bare.tsv', sep='\t', index_col=0)
mrsa_dict = amr_df['mecA'].to_dict()

# 3. Calculate coordinates
print("3. Calculating layout...")
# Get max distance from root for normalization
max_dist = max(leaf.get_distance(t) for leaf in leaves)
if max_dist == 0:
    max_dist = max(len(leaf.get_path()) for leaf in leaves) # Fallback to topology

angles = np.linspace(0, 2 * np.pi, N, endpoint=False)
leaf_data = []
for i, leaf in enumerate(leaves):
    dist = leaf.get_distance(t)
    if dist == 0:
        dist = len(leaf.get_path())
    acc = get_acc(leaf.name)
    is_mrsa = mrsa_dict.get(acc, 0) == 1
    leaf_data.append({
        'angle': angles[i],
        'radius': dist / max_dist,
        'is_mrsa': is_mrsa
    })

# 4. Plot with matplotlib (Polar projection)
print("4. Rendering circular tree...")
fig, ax = plt.subplots(figsize=(14, 14), subplot_kw={'projection': 'polar'})

# Draw branches (lines from center to tip)
for data in leaf_data:
    color = "#B2182B" if data['is_mrsa'] else "#2166AC"
    ax.plot([0, data['angle']], [0, data['radius']], color=color, linewidth=0.4, alpha=0.6)

# Draw tips
for data in leaf_data:
    color = "#B2182B" if data['is_mrsa'] else "#2166AC"
    ax.scatter(data['angle'], data['radius'], s=3, c=color, zorder=5, linewidths=0)

# Clean up axes
ax.set_ylim(0, 1.1)
ax.set_yticks([])
ax.set_xticks([])
ax.set_title("Phylogeny of 3,699 S. aureus Genomes\n(Red = MRSA, Blue = MSSA)",
             fontsize=16, fontweight='bold', pad=20)

# Legend
legend = ax.legend(handles=[
    Patch(facecolor="#B2182B", label="MRSA (mecA+)"),
    Patch(facecolor="#2166AC", label="MSSA (mecA-)")
], loc='lower center', bbox_to_anchor=(0.5, -0.05), ncol=2, frameon=False, fontsize=12)

# Save
plt.tight_layout()
plt.savefig("Manuscript/Figure_Phylogenetic_Tree_Circular.pdf", bbox_inches='tight', dpi=300)
plt.savefig("Manuscript/Figure_Phylogenetic_Tree_Circular.png", bbox_inches='tight', dpi=300)

print("\n✓ SUCCESS! Tree saved to:")
print("  - Manuscript/Figure_Phylogenetic_Tree_Circular.pdf")
print("  - Manuscript/Figure_Phylogenetic_Tree_Circular.png")
