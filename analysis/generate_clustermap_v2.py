import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import sys
import re
from matplotlib.patches import Patch

sys.setrecursionlimit(10000)

def extract_accession(gid):
    m = re.search(r'(GC[AF]_\d+\.\d+)', str(gid))
    return m.group(1) if m else str(gid)

print("Loading data...")
phylo_df = pd.read_csv('results/metabolic_reactions_phylo_signal_NAMED.tsv', sep='\t')
rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
amr_df = pd.read_csv('results/amrfinder_presence_absence_qc3699_bare.tsv', sep='\t', index_col=0)

# Normalize IDs
rxn_df.index = [extract_accession(x) for x in rxn_df.index]
rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]

# Get top 10 reactions
clonal = phylo_df[phylo_df['signal_type'] == 'Clonal'].sort_values('D').head(5)
hgt = phylo_df[phylo_df['signal_type'] == 'HGT-associated'].sort_values('D', ascending=False).head(5)
top_reactions = pd.concat([clonal, hgt])['reaction'].tolist()

# Subset matrix
subset = rxn_df[top_reactions].copy()
common_idx = subset.index.intersection(amr_df.index)
subset = subset.loc[common_idx]
mrsa_status = amr_df.loc[common_idx, 'mecA']

# Sort rows: MRSA first, then MSSA
sort_order = mrsa_status.sort_values(ascending=False).index
subset = subset.loc[sort_order]

# 1. Create cleaner column labels (fixes the "..." truncation)
col_labels = []
for r in top_reactions:
    name = phylo_df[phylo_df['reaction'] == r]['reaction_name'].values[0]
    # Shorten the very long fatty acid names for better readability
    if 'Acetyl CoA C acyltransferase' in name:
        name = 'Acyl-CoA transferase (C12)'
    elif '3 hydroxyacyl CoA dehydratase' in name:
        name = '3-hydroxyacyl-CoA dehydratase (C16)'
    elif 'Imidazoleglycerol-phosphate' in name:
        name = 'Imidazoleglycerol-P dehydratase'
    elif 'Ribitol transport in via' in name:
        name = 'Ribitol transport'
    elif 'Nucleoside-triphosphatase' in name:
        name = 'Nucleoside-triphosphatase'
    elif 'CTP synthase' in name:
        name = 'CTP synthase'
    col_labels.append(name)

# 2. Prepare row colors for seaborn (fixes the messy side bar)
row_colors_df = pd.DataFrame({'Status': mrsa_status.loc[sort_order].map({1: '#B2182B', 0: '#2166AC'})})

print("Generating improved heatmap...")
g = sns.clustermap(
    subset, 
    cmap='RdBu_r',      
    col_cluster=False,  
    row_cluster=False,  
    figsize=(10, 14), # Wider figure to fit labels
    cbar_pos=(0.02, 0.8, 0.05, 0.15),
    xticklabels=col_labels,
    yticklabels=False,
    row_colors=row_colors_df,
    colors_ratio=0.03 # Width of the side colorbar
)

# Rotate x-axis labels so they are fully visible
plt.setp(g.ax_heatmap.get_xticklabels(), rotation=45, ha='right', fontsize=10)

# Add a clean legend for MRSA/MSSA
legend_elements = [Patch(facecolor='#B2182B', label='MRSA'),
                   Patch(facecolor='#2166AC', label='MSSA')]
g.ax_row_colors.legend(handles=legend_elements, loc='center left', 
                       bbox_to_anchor=(1.02, 0.5), frameon=False, fontsize=12)

g.fig.suptitle("Metabolic Divergence: MRSA (top) vs MSSA (bottom)", y=1.02, fontsize=14)

# Save directly to Manuscript folder
plt.savefig("Manuscript/metabolic_clustermap_v2.pdf", bbox_inches='tight', dpi=300)
print("✓ Improved Clustermap saved to Manuscript/metabolic_clustermap_v2.pdf")
