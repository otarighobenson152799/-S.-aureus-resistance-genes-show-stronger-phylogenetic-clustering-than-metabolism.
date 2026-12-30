import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# Load data
phylo_df = pd.read_csv('results/metabolic_reactions_phylo_signal_NAMED.tsv', sep='\t')
rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)

# Get top 10 reactions
clonal = phylo_df[phylo_df['signal_type'] == 'Clonal'].sort_values('D').head(5)
hgt = phylo_df[phylo_df['signal_type'] == 'HGT-associated'].sort_values('D', ascending=False).head(5)
top_reactions = pd.concat([clonal, hgt])['reaction'].tolist()

# Subset matrix
subset = rxn_df[top_reactions].copy()

# Create clustermap
g = sns.clustermap(
    subset, 
    cmap='RdBu_r',      # Red for present (1), Blue for absent (0)
    col_cluster=False,  # Keep columns in the order we selected
    row_cluster=True,   # Cluster the 3,699 genomes
    figsize=(10, 15),
    cbar_pos=(0.02, 0.8, 0.05, 0.15),
    xticklabels=[phylo_df[phylo_df['reaction']==r]['reaction_name'].values[0] for r in top_reactions]
)

# Rotate column labels
plt.setp(g.ax_heatmap.get_xticklabels(), rotation=45, ha='right')
g.fig.suptitle("Metabolic Reaction Presence/Absence (Clustered)", y=1.02)

plt.savefig("results/metabolic_clustermap.pdf", bbox_inches='tight')
print("✓ Clustermap saved to results/metabolic_clustermap.pdf")
