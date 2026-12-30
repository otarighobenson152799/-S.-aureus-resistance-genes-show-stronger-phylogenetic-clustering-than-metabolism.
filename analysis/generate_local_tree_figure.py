#!/usr/bin/env python3
import pandas as pd
import re
from ete3 import Tree, TreeStyle, NodeStyle, faces, RectFace

print("="*70)
print("GENERATING LOCAL PHYLOGENETIC FIGURE (ete3)")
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

# 3. Load metabolic data
print("2. Loading metabolic reaction data...")
phylo_df = pd.read_csv('results/metabolic_reactions_phylo_signal_NAMED.tsv', sep='\t')
rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
rxn_df.index = [get_accession(x) for x in rxn_df.index]
rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]

# Select top 5 Clonal and top 5 HGT
clonal = phylo_df[phylo_df['signal_type'] == 'Clonal'].sort_values('D').head(5)
hgt = phylo_df[phylo_df['signal_type'] == 'HGT-associated'].sort_values('D', ascending=False).head(5)
top_reactions = pd.concat([clonal, hgt])

# Create a lookup dictionary for fast access
reaction_data = {}
for _, row in top_reactions.iterrows():
    rxn_id = row['reaction']
    rxn_name = row['reaction_name']
    # Store: (name, signal_type)
    reaction_data[rxn_id] = {
        'name': rxn_name,
        'signal': row['signal_type'],
        'vector': rxn_df[rxn_id].to_dict()
    }

print(f"3. Selected {len(top_reactions)} reactions for visualization.")

# 4. Define the layout function (draws the heatmap squares)
def layout(node):
    if node.is_leaf():
        for i, (rxn_id, data) in enumerate(reaction_data.items()):
            val = data['vector'].get(node.name, 0)
            
            # Color logic: Blue for Clonal, Red for HGT
            if val == 1:
                color = "#2166AC" if data['signal'] == 'Clonal' else "#B2182B"
            else:
                color = "#FFFFFF" # White for absent
            
            # Draw a square (RectFace)
            # width=15, height=15
            f = RectFace(15, 15, color, color)
            f.border.width = 1
            f.border.color = "#CCCCCC" # Light grey border
            faces.add_face_to_node(f, node, column=i, position="aligned")

# 5. Configure Tree Style
ts = TreeStyle()
ts.show_leaf_name = False # Hide names (too crowded for 3699 tips)
ts.mode = "r"             # "r" for rectangular, "c" for circular
ts.layout_fn = layout
ts.title.add_face(faces.TextFace("Metabolic Divergence in 3,699 S. aureus Genomes", fsize=14), column=0)

# Add a legend
ts.legend.add_face(faces.TextFace("Clonal (Lineage Marker)", fsize=10), column=0)
ts.legend.add_face(RectFace(15, 15, "#2166AC", "#2166AC"), column=1)
ts.legend.add_face(faces.TextFace("HGT-Associated (Mobile)", fsize=10), column=2)
ts.legend.add_face(RectFace(15, 15, "#B2182B", "#B2182B"), column=3)
ts.legend.add_face(faces.TextFace("Absent", fsize=10), column=4)
ts.legend.add_face(RectFace(15, 15, "#FFFFFF", "#FFFFFF"), column=5)

# 6. Render the PDF
print("\n4. Rendering PDF (this may take 1-2 minutes for 3,699 tips)...")
output_file = "results/final_metabolic_tree_ete3.pdf"
t.render(output_file, w=1200, tree_style=ts) # w=1200 sets the width in pixels

print(f"\n✓ SUCCESS! Figure saved to: {output_file}")
print("  Open this PDF to view your final publication-ready tree.")
