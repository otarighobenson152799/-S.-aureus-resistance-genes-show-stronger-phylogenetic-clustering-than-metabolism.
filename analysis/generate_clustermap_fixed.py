import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import sys
import re

# Increase recursion limit just in case
sys.setrecursionlimit(10000)

def extract_accession(gid):
    m = re.search(r'(GC[AF]_\d+\.\d+)', str(gid))
    return m.group(1) if m else str(gid)

print("Loading data...")
phylo_df = pd.read_csv('results/metabolic_reactions_phylo_signal_NAMED.tsv', sep='\t')
rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
amr_df = pd.read_csv('results/amrfinder_presence_absence_qc3699_bare.tsv', sep='\t', index_col=0)

# FIX: Normalize rxn_df index to bare accessions
print("Normalizing reaction matrix IDs...")
rxn_df.index = [extract_accession(x) for x in rxn_df.index]
rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]

# Get top 10 reactions
clonal = phylo_df[phylo_df['signal_type'] == 'Clonal'].sort_values('D').head(5)
hgt = phylo_df[phylo_df['signal_type'] == 'HGT-associated'].sort_values('D', ascending=False).head(5)
top_reactions = pd.concat([clonal, hgt])['reaction'].tolist()

# Subset matrix and align with AMR data
subset = rxn_df[top_reactions].copy()
common_idx = subset.index.intersection(amr_df.index)
print(f"Found {len(common_idx)} common genomes.")

subset = subset.loc[common_idx]
mrsa_status = amr_df.loc[common_idx, 'mecA']

# Sort rows: MRSA first, then MSSA
sort_order = mrsa_status.sort_values(ascending=False).index
subset = subset.loc[sort_order]

# Create custom column labels (shortened for readability)
col_labels = []
for r in top_reactions:
    name = phylo_df[phylo_df['reaction'] == r]['reaction_name'].values[0]
    if len(name) > 25:
        name = name[:22] + "..."
    col_labels.append(name)

print("Generating heatmap...")
g = sns.clustermap(
    subset, 
    cmap='RdBu_r',      
    col_cluster=False,  
    row_cluster=False,  
    figsize=(8, 12),
    cbar_pos=(0.02, 0.8, 0.05, 0.15),
    xticklabels=col_labels,
    yticklabels=False   
)

g.fig.suptitle("Metabolic Divergence: MRSA (top) vs MSSA (bottom)", y=1.02, fontsize=14)

# Add a color bar on the left to show MRSA vs MSSA
from matplotlib.colors import ListedColormap
cmap_status = ListedColormap(['#B2182B', '#2166AC']) 
g.ax_row_colors = g.fig.add_axes([0.01, 0.1, 0.02, 0.7]) 
status_array = mrsa_status.loc[sort_order].values.reshape(-1, 1)
g.ax_row_colors.imshow(status_array, aspect='auto', cmap=cmap_status)
g.ax_row_colors.set_xticks([])
g.ax_row_colors.set_yticks([])
g.ax_row_colors.set_title("MRSA\nMSSA", fontsize=8)

plt.savefig("results/metabolic_clustermap_fixed.pdf", bbox_inches='tight', dpi=300)
print("✓ Clustermap saved to results/metabolic_clustermap_fixed.pdf")
