#!/usr/bin/env python3
"""
Generate a publication-quality circular phylogenetic tree colored by MRSA/MSSA status.
"""

import pandas as pd
import re
from ete3 import Tree, TreeStyle, NodeStyle, faces, TextFace, CircleFace
import sys

print("="*70)
print("GENERATING CIRCULAR PHYLOGENETIC TREE")
print("="*70)

# 1. Helper to clean genome IDs
def get_accession(name):
    m = re.search(r'(GC[AF]_\d+\.\d+)', name)
    return m.group(1) if m else name

# 2. Load the exact phylogeny
print("\n1. Loading tree (3,699 tips)...")
t = Tree("results/veryfasttree_core414.nwk", format=1)
for leaf in t:
    leaf.name = get_accession(leaf.name)

# 3. Load AMR data for coloring
print("2. Loading MRSA/MSSA status...")
amr_df = pd.read_csv('results/amrfinder_presence_absence_qc3699_bare.tsv', sep='\t', index_col=0)
mrsa_dict = amr_df['mecA'].to_dict()

# 4. Define the layout function
def layout(node):
    if node.is_leaf():
        # Set node style (small dots for tips)
        nstyle = NodeStyle()
        nstyle["fgcolor"] = "black"
        nstyle["size"] = 0
        node.set_style(nstyle)
        
        # Determine color based on MRSA status
        status = mrsa_dict.get(node.name, 0)
        color = "#B2182B" if status == 1 else "#2166AC" # Red for MRSA, Blue for MSSA
        
        # Draw a colored circle at the tip
        # width=10, height=10
        f = CircleFace(10, color, style="circle")
        f.margin.left = 5
        faces.add_face_to_node(f, node, column=0, position="branch-right")

# 5. Configure Tree Style for Circular Layout
ts = TreeStyle()
ts.mode = "c"             # "c" for circular
ts.show_leaf_name = False # Hide names (too crowded for 3699 tips)
ts.layout_fn = layout
ts.show_scale = False     # Hide branch length scale (cleaner look)

# Add Title
ts.title.add_face(TextFace("Phylogeny of 3,699 S. aureus Genomes", fsize=16, fstyle="italic"), column=0)
ts.title.add_face(TextFace(" ", fsize=10), column=0) # Spacer

# Add Legend
ts.legend.add_face(TextFace("MRSA (mecA+)", fsize=12), column=0)
ts.legend.add_face(CircleFace(10, "#B2182B", style="circle"), column=1)
ts.legend.add_face(TextFace("  MSSA (mecA-)", fsize=12), column=2)
ts.legend.add_face(CircleFace(10, "#2166AC", style="circle"), column=3)

# 6. Render the PDF
print("\n3. Rendering circular tree (this may take 1-2 minutes)...")
output_pdf = "Manuscript/Figure_Phylogenetic_Tree_Circular.pdf"
output_png = "Manuscript/Figure_Phylogenetic_Tree_Circular.png"

# w=1200 sets the width in pixels. For circular, this controls the diameter.
t.render(output_pdf, w=1500, tree_style=ts) 
t.render(output_png, w=1500, tree_style=ts)

print(f"\n✓ SUCCESS! Tree saved to:")
print(f"  - {output_pdf}")
print(f"  - {output_png}")
print("\nOpen the PDF to view your final publication-ready circular tree.")
