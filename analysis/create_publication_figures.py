#!/usr/bin/env python3
"""Publication-quality figures for the metabolic divergence analysis"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')
import seaborn as sns

plt.rcParams.update({
    'font.size': 10,
    'axes.titlesize': 12,
    'axes.labelsize': 11,
    'figure.dpi': 150,
    'savefig.dpi': 300,
    'savefig.bbox': 'tight'
})

# ============================================================
# FIGURE 1: AMR Phylogenetic Signal (Fritz Purvis D)
# ============================================================
print("Creating Figure 1: AMR Phylogenetic Signal...")
phylo_df = pd.read_csv('results/fritz_purvis_D_all_amr_v2.tsv', sep='\t')
phylo_df = phylo_df.sort_values('D')

phylo_df['signal_type'] = phylo_df['p_brownian'].apply(
    lambda x: 'Clonal (D<0.5)' if pd.notna(x) and x > 0.5 else 'HGT-associated'
)

fig, ax = plt.subplots(figsize=(10, 12))
colors = ['#2166AC' if s == 'Clonal (D<0.5)' else '#B2182B' for s in phylo_df['signal_type']]
ax.barh(range(len(phylo_df)), phylo_df['D'], color=colors)
ax.set_yticks(range(len(phylo_df)))
ax.set_yticklabels(phylo_df['gene'], fontsize=8)
ax.set_xlabel('Fritz Purvis D-statistic')
ax.set_title('Phylogenetic Signal of AMR Genes in 3,699 S. aureus Genomes')
ax.axvline(0, color='black', linewidth=0.5, linestyle='--')
ax.axvline(1, color='grey', linewidth=0.5, linestyle=':')
ax.text(0.02, 0.98, 'D ≈ 0: Strongly clonal\nD ≈ 1: Random/HGT-associated',
        transform=ax.transAxes, va='top', fontsize=9,
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

from matplotlib.patches import Patch
legend_elements = [Patch(facecolor='#2166AC', label='Clonal (p_brownian > 0.5)'),
                   Patch(facecolor='#B2182B', label='HGT-associated')]
ax.legend(handles=legend_elements, loc='lower right')

plt.tight_layout()
plt.savefig('results/figure1_amr_phylo_signal.pdf')
plt.savefig('results/figure1_amr_phylo_signal.png')
print("  Saved: figure1_amr_phylo_signal.pdf/png")
plt.close()

# ============================================================
# FIGURE 2: Metabolic Divergence Volcano Plot
# ============================================================
print("Creating Figure 2: Metabolic Divergence...")
mrsa_df = pd.read_csv('results/mrsa_vs_mssa_metabolic_filtered.tsv', sep='\t')
mrsa_df['neg_log_p'] = -np.log10(mrsa_df['p_adjusted'].clip(lower=1e-300))
mrsa_df['log_or'] = np.log2(mrsa_df['odds_ratio'].clip(lower=0.001))

def categorize(row):
    if row['p_adjusted'] < 0.05 and row['odds_ratio'] > 1:
        return 'MRSA-enriched'
    elif row['p_adjusted'] < 0.05 and row['odds_ratio'] < 1:
        return 'MSSA-enriched'
    return 'Not significant'

mrsa_df['category'] = mrsa_df.apply(categorize, axis=1)

fig, ax = plt.subplots(figsize=(10, 8))
palette = {'Not significant': '#BDBDBD', 'MRSA-enriched': '#B2182B', 'MSSA-enriched': '#2166AC'}

for cat, color in palette.items():
    subset = mrsa_df[mrsa_df['category'] == cat]
    ax.scatter(subset['log_or'], subset['neg_log_p'],
               c=color, label=f"{cat} (n={len(subset)})",
               alpha=0.6, s=20, edgecolors='none')

ax.axhline(-np.log10(0.05), color='grey', linewidth=0.8, linestyle='--')
ax.axvline(0, color='black', linewidth=0.5, linestyle='--')
ax.set_xlabel('log2(Odds Ratio) — MRSA vs MSSA')
ax.set_ylabel('-log10(adjusted p-value)')
ax.set_title('Metabolic Divergence: MRSA vs MSSA (3,699 genomes)')
ax.legend(loc='upper right')

plt.tight_layout()
plt.savefig('results/figure2_metabolic_divergence.pdf')
plt.savefig('results/figure2_metabolic_divergence.png')
print("  Saved: figure2_metabolic_divergence.pdf/png")
plt.close()

# ============================================================
# FIGURE 3: Reaction-AMR Co-occurrence Heatmap
# ============================================================
print("Creating Figure 3: Co-occurrence Heatmap...")
cooccur_df = pd.read_csv('results/metabolic_amr_cooccurrence.tsv', sep='\t')

top_rxns = (cooccur_df.groupby('reaction')['jaccard_similarity']
            .max().sort_values(ascending=False).head(20).index)
top_amr = (cooccur_df.groupby('amr_gene')['jaccard_similarity']
           .max().sort_values(ascending=False).head(15).index)

heatmap_data = cooccur_df[cooccur_df['reaction'].isin(top_rxns) &
                          cooccur_df['amr_gene'].isin(top_amr)]
heatmap_wide = heatmap_data.pivot_table(index='reaction', columns='amr_gene',
                                        values='jaccard_similarity', fill_value=0)

fig, ax = plt.subplots(figsize=(12, 10))
sns.heatmap(heatmap_wide, cmap='Reds', vmin=0, vmax=1,
            linewidths=0.5, linecolor='white', ax=ax,
            cbar_kws={'label': 'Jaccard Similarity'})
ax.set_title('Metabolic Reaction × AMR Gene Co-occurrence\n(Top 20 reactions × Top 15 AMR genes)')
ax.set_xlabel('AMR Gene')
ax.set_ylabel('Metabolic Reaction')
plt.xticks(rotation=45, ha='right', fontsize=9)
plt.yticks(fontsize=8)

plt.tight_layout()
plt.savefig('results/figure3_cooccurrence_heatmap.pdf')
plt.savefig('results/figure3_cooccurrence_heatmap.png')
print("  Saved: figure3_cooccurrence_heatmap.pdf/png")
plt.close()

print("\n✓ All figures saved to results/")
