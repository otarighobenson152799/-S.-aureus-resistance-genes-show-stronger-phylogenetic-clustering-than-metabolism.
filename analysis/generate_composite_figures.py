#!/usr/bin/env python3
"""
Generate comprehensive multi-panel figures for the manuscript.
Figure 1: Dataset Overview & Phylogenetic Framework
Figure 2: Metabolic Divergence: MRSA vs MSSA
Figure 3: Phylogenetic Drivers of Metabolic Variation
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.gridspec as gridspec
import re
from matplotlib.patches import Patch

# Set style
sns.set_theme(style="whitegrid", font_scale=1.1)
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']
plt.rcParams['axes.linewidth'] = 1.2

# Colors
COLOR_MRSA = '#B2182B'
COLOR_MSSA = '#2166AC'
COLOR_CLONAL = '#2166AC'
COLOR_HGT = '#B2182B'
COLOR_NEUTRAL = '#7f7f7f'

def extract_accession(gid):
    m = re.search(r'(GC[AF]_\d+\.\d+)', str(gid))
    return m.group(1) if m else str(gid)

print("="*70)
print("LOADING DATA")
print("="*70)

# 1. AMR Data
amr_df = pd.read_csv('results/amrfinder_presence_absence_qc3699_bare.tsv', sep='\t', index_col=0)
print(f"AMR matrix: {amr_df.shape}")

# 2. Reaction Data (Normalize IDs)
rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
rxn_df.index = [extract_accession(x) for x in rxn_df.index]
rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]
print(f"Reaction matrix: {rxn_df.shape}")

# 3. QC Data
qc_df = pd.read_csv('results/metabolic_model_qc.tsv', sep='\t', index_col=0)
print(f"QC data: {qc_df.shape}")

# 4. Phylogenetic Signal (AMR)
phylo_amr_df = pd.read_csv('results/fritz_purvis_D_all_amr_v2.tsv', sep='\t')
print(f"AMR phylo signal: {len(phylo_amr_df)} genes")

# 5. Metabolic Divergence
divergence_df = pd.read_csv('results/mrsa_vs_mssa_metabolic_filtered.tsv', sep='\t')
print(f"Metabolic divergence: {len(divergence_df)} reactions")

# 6. Metabolic Phylogenetic Signal
metabolic_phylo_df = pd.read_csv('results/metabolic_reactions_phylo_signal_NAMED.tsv', sep='\t')
print(f"Metabolic phylo signal: {len(metabolic_phylo_df)} reactions")

# 7. Co-occurrence
cooccur_df = pd.read_csv('results/metabolic_amr_cooccurrence.tsv', sep='\t')
print(f"Co-occurrence: {len(cooccur_df)} pairs")

# Common index for grouping
common_idx = rxn_df.index.intersection(amr_df.index)
mrsa_mask = amr_df.loc[common_idx, 'mecA'] == 1
mssa_mask = amr_df.loc[common_idx, 'mecA'] == 0
n_mrsa = mrsa_mask.sum()
n_mssa = mssa_mask.sum()
print(f"\nMRSA: {n_mrsa}, MSSA: {n_mssa}")

# ============================================================
# FIGURE 1: Dataset Overview & Phylogenetic Framework
# ============================================================
print("\n" + "="*70)
print("GENERATING FIGURE 1: Dataset Overview")
print("="*70)

fig1 = plt.figure(figsize=(16, 12))
gs1 = gridspec.GridSpec(2, 2, figure=fig1, hspace=0.3, wspace=0.3)

# Panel A: Top 15 AMR Genes by Prevalence
axA = fig1.add_subplot(gs1[0, 0])
amr_prevalence = (amr_df.sum() / len(amr_df)).sort_values(ascending=False).head(15)
amr_prevalence.plot(kind='barh', ax=axA, color=COLOR_MRSA, edgecolor='black', linewidth=0.5)
axA.set_xlabel('Prevalence')
axA.set_title('A. Top 15 AMR Genes by Prevalence', fontweight='bold', loc='left')
axA.invert_yaxis()

# Panel B: Metabolic Model Complexity
axB = fig1.add_subplot(gs1[0, 1])
qc_melt = qc_df[['n_reactions', 'n_metabolites', 'n_genes']].melt(var_name='Feature', value_name='Count')
sns.boxplot(data=qc_melt, x='Feature', y='Count', ax=axB, palette=[COLOR_MSSA, COLOR_MRSA, COLOR_NEUTRAL])
axB.set_ylabel('Count')
axB.set_title('B. Metabolic Model Complexity (n=3,699)', fontweight='bold', loc='left')
axB.tick_params(axis='x', rotation=45)

# Panel C: Growth Capability Distribution
axC = fig1.add_subplot(gs1[1, 0])
sns.histplot(qc_df['biomass_LB'].dropna(), bins=50, ax=axC, color=COLOR_MSSA, kde=True)
axC.set_xlabel('Biomass Flux (LB Medium)')
axC.set_ylabel('Frequency')
axC.set_title('C. Growth Capability Distribution', fontweight='bold', loc='left')

# Panel D: AMR Phylogenetic Signal (Fritz Purvis D)
axD = fig1.add_subplot(gs1[1, 1])
phylo_amr_sorted = phylo_amr_df.sort_values('D')
colors_d = [COLOR_CLONAL if p > 0.5 else COLOR_HGT for p in phylo_amr_sorted['p_brownian']]
phylo_amr_sorted.plot(x='gene', y='D', kind='barh', ax=axD, color=colors_d, edgecolor='black', linewidth=0.3, legend=False)
axD.set_xlabel('Fritz Purvis D-statistic')
axD.set_title('D. Phylogenetic Signal of AMR Genes', fontweight='bold', loc='left')
axD.axvline(0, color='black', linewidth=0.8, linestyle='--')
# Legend
legend_elements = [Patch(facecolor=COLOR_CLONAL, label='Clonal (p_brownian > 0.5)'),
                   Patch(facecolor=COLOR_HGT, label='HGT-associated')]
axD.legend(handles=legend_elements, loc='lower right', fontsize=9)

plt.savefig('Manuscript/Figure1_Dataset_Overview.pdf', bbox_inches='tight', dpi=300)
plt.savefig('Manuscript/Figure1_Dataset_Overview.png', bbox_inches='tight', dpi=300)
print("✓ Saved: Manuscript/Figure1_Dataset_Overview.pdf")

# ============================================================
# FIGURE 2: Metabolic Divergence: MRSA vs MSSA
# ============================================================
print("\n" + "="*70)
print("GENERATING FIGURE 2: Metabolic Divergence")
print("="*70)

fig2 = plt.figure(figsize=(16, 12))
gs2 = gridspec.GridSpec(2, 2, figure=fig2, hspace=0.3, wspace=0.3)

# Panel A: Volcano Plot
axA2 = fig2.add_subplot(gs2[0, 0])
divergence_df['neg_log_p'] = -np.log10(divergence_df['p_adjusted'].clip(lower=1e-300))
divergence_df['log_or'] = np.log2(divergence_df['odds_ratio'].clip(lower=0.001))

def categorize(row):
    if row['p_adjusted'] < 0.05 and row['odds_ratio'] > 1: return 'MRSA-enriched'
    elif row['p_adjusted'] < 0.05 and row['odds_ratio'] < 1: return 'MSSA-enriched'
    return 'Not significant'
divergence_df['category'] = divergence_df.apply(categorize, axis=1)

palette_v = {'Not significant': '#BDBDBD', 'MRSA-enriched': COLOR_MRSA, 'MSSA-enriched': COLOR_MSSA}
for cat, color in palette_v.items():
    subset = divergence_df[divergence_df['category'] == cat]
    axA2.scatter(subset['log_or'], subset['neg_log_p'], c=color, label=f"{cat} (n={len(subset)})", alpha=0.6, s=15, edgecolors='none')
axA2.axhline(-np.log10(0.05), color='grey', linewidth=0.8, linestyle='--')
axA2.axvline(0, color='black', linewidth=0.5, linestyle='--')
axA2.set_xlabel('log2(Odds Ratio)')
axA2.set_ylabel('-log10(adjusted p-value)')
axA2.set_title('A. Metabolic Divergence: MRSA vs MSSA', fontweight='bold', loc='left')
axA2.legend(loc='upper right', fontsize=9)

# Panel B: Prevalence of Key Metabolic Traits
axB2 = fig2.add_subplot(gs2[0, 1])
# Get top 5 clonal and top 5 HGT
top_clonal = metabolic_phylo_df[metabolic_phylo_df['signal_type'] == 'Clonal'].sort_values('D').head(5)['reaction']
top_hgt = metabolic_phylo_df[metabolic_phylo_df['signal_type'] == 'HGT-associated'].sort_values('D', ascending=False).head(5)['reaction']
key_reactions = list(top_clonal) + list(top_hgt)

prevalence_data = []
for rxn in key_reactions:
    if rxn in rxn_df.columns:
        p_mrsa = rxn_df.loc[common_idx, rxn][mrsa_mask].mean() * 100
        p_mssa = rxn_df.loc[common_idx, rxn][mssa_mask].mean() * 100
        name = metabolic_phylo_df[metabolic_phylo_df['reaction'] == rxn]['reaction_name'].values[0]
        # Shorten name
        if len(name) > 20: name = name[:17] + "..."
        prevalence_data.append({'Reaction': name, 'MRSA': p_mrsa, 'MSSA': p_mssa, 'Type': 'Clonal' if rxn in top_clonal else 'HGT'})

prev_df = pd.DataFrame(prevalence_data).melt(id_vars=['Reaction', 'Type'], var_name='Group', value_name='Prevalence (%)')
sns.barplot(data=prev_df, x='Reaction', y='Prevalence (%)', hue='Group', ax=axB2, palette=[COLOR_MRSA, COLOR_MSSA])
axB2.set_xticklabels(axB2.get_xticklabels(), rotation=45, ha='right', fontsize=9)
axB2.set_title('B. Prevalence of Key Metabolic Traits', fontweight='bold', loc='left')
axB2.legend(title='Group')

# Panel C: Total Reaction Content
axC2 = fig2.add_subplot(gs2[1, 0])
rxn_counts = rxn_df.loc[common_idx].sum(axis=1)
rxn_counts_df = pd.DataFrame({'Reactions': rxn_counts, 'Group': ['MRSA' if m else 'MSSA' for m in mrsa_mask]})
sns.boxplot(data=rxn_counts_df, x='Group', y='Reactions', ax=axC2, palette=[COLOR_MRSA, COLOR_MSSA])
axC2.set_title('C. Total Reaction Content per Genome', fontweight='bold', loc='left')

# Panel D: MRSA/MSSA and MecC/MecA Distribution
axD2 = fig2.add_subplot(gs2[1, 1])
counts = {'MRSA (mecA+)': n_mrsa, 'MSSA (mecA-)': n_mssa, 'MecC': (amr_df['mecC'] == 1).sum()}
bars = axD2.bar(counts.keys(), counts.values(), color=[COLOR_MRSA, COLOR_MSSA, '#8E44AD'], edgecolor='black')
axD2.set_ylabel('Number of Genomes')
axD2.set_title('D. Dataset Composition', fontweight='bold', loc='left')
for bar in bars:
    yval = bar.get_height()
    axD2.text(bar.get_x() + bar.get_width()/2, yval + 50, int(yval), ha='center', va='bottom', fontweight='bold')

plt.savefig('Manuscript/Figure2_Metabolic_Divergence.pdf', bbox_inches='tight', dpi=300)
plt.savefig('Manuscript/Figure2_Metabolic_Divergence.png', bbox_inches='tight', dpi=300)
print("✓ Saved: Manuscript/Figure2_Metabolic_Divergence.pdf")

# ============================================================
# FIGURE 3: Phylogenetic Drivers of Metabolic Variation
# ============================================================
print("\n" + "="*70)
print("GENERATING FIGURE 3: Phylogenetic Drivers")
print("="*70)

fig3 = plt.figure(figsize=(16, 12))
gs3 = gridspec.GridSpec(2, 2, figure=fig3, hspace=0.3, wspace=0.3)

# Panel A: Metabolic Phylogenetic Signal
axA3 = fig3.add_subplot(gs3[0, 0])
met_phylo_sorted = metabolic_phylo_df.sort_values('D')
colors_met = [COLOR_CLONAL if s == 'Clonal' else COLOR_HGT for s in met_phylo_sorted['signal_type']]
met_phylo_sorted.plot(x='reaction_name', y='D', kind='barh', ax=axA3, color=colors_met, edgecolor='black', linewidth=0.3, legend=False)
axA3.set_xlabel('Fritz Purvis D-statistic')
axA3.set_title('A. Phylogenetic Signal of Metabolic Reactions', fontweight='bold', loc='left')
axA3.set_yticklabels(axA3.get_yticklabels(), fontsize=8)
axA3.axvline(0, color='black', linewidth=0.8, linestyle='--')
legend_elements3 = [Patch(facecolor=COLOR_CLONAL, label='Clonal'), Patch(facecolor=COLOR_HGT, label='HGT-associated')]
axA3.legend(handles=legend_elements3, loc='lower right', fontsize=9)

# Panel B: Co-occurrence Strength vs AMR Phylogenetic Signal
axB3 = fig3.add_subplot(gs3[0, 1])
# Merge cooccur with amr phylo signal
cooccur_merged = cooccur_df.merge(phylo_amr_df[['gene', 'D']], left_on='amr_gene', right_on='gene', suffixes=('', '_amr'))
sns.scatterplot(data=cooccur_merged, x='amr_D', y='jaccard_similarity', hue='metabolic_direction', ax=axB3, palette=[COLOR_MRSA, COLOR_MSSA], alpha=0.6, s=40, edgecolors='none')
axB3.set_xlabel('AMR Gene D-statistic')
axB3.set_ylabel('Jaccard Similarity (Co-occurrence)')
axB3.set_title('B. Metabolic-AMR Co-occurrence vs Phylogenetic Signal', fontweight='bold', loc='left')
axB3.axvline(0.5, color='grey', linewidth=0.8, linestyle='--', label='D=0.5 threshold')
axB3.legend(title='Direction')

# Panel C: Top Co-occurrence Heatmap
axC3 = fig3.add_subplot(gs3[1, 0])
top_rxns = cooccur_df.groupby('reaction')['jaccard_similarity'].max().sort_values(ascending=False).head(15).index
top_amr = cooccur_df.groupby('amr_gene')['jaccard_similarity'].max().sort_values(ascending=False).head(10).index
heatmap_data = cooccur_df[cooccur_df['reaction'].isin(top_rxns) & cooccur_df['amr_gene'].isin(top_amr)]
heatmap_wide = heatmap_data.pivot_table(index='reaction', columns='amr_gene', values='jaccard_similarity', fill_value=0)
sns.heatmap(heatmap_wide, cmap='Reds', vmin=0, vmax=1, linewidths=0.5, linecolor='white', ax=axC3, cbar_kws={'label': 'Jaccard'})
axC3.set_title('C. Top Metabolic-AMR Co-occurrence', fontweight='bold', loc='left')
axC3.set_xticklabels(axC3.get_xticklabels(), rotation=45, ha='right', fontsize=9)
axC3.set_yticklabels(axC3.get_yticklabels(), fontsize=8)

# Panel D: Summary of Key Findings (Text Box)
axD3 = fig3.add_subplot(gs3[1, 1])
axD3.axis('off')
summary_text = """
KEY FINDINGS:

1. MRSA Metabolism is Clonal
   • Driven by lineage expansion (CC5, CC8)
   • Key traits: Ribitol transport, 
     Imidazoleglycerol-P dehydratase
   • D-statistic < 0 (highly clustered)

2. MSSA Metabolism is HGT-Associated
   • Driven by niche adaptation
   • Key traits: Fatty acid oxidation,
     Enterobactin siderophore system
   • D-statistic > 0.5 (mobile elements)

3. Co-selection Pattern
   • Metabolic traits co-occur with 
     HGT-associated AMR genes (tetK, blaZ)
   • NOT strongly linked to mecA (clonal)

4. Rare mecC Genomes (n=9)
   • Show distinct metabolic profile
   • 63 reactions enriched vs mecA
   • Hypothesis-generating for future study
"""
axD3.text(0.05, 0.95, summary_text, transform=axD3.transAxes, fontsize=11,
          verticalalignment='top', fontfamily='monospace',
          bbox=dict(boxstyle='round', facecolor='#F8F9FA', alpha=0.8, edgecolor='black'))
axD3.set_title('D. Biological Interpretation', fontweight='bold', loc='left', pad=20)

plt.savefig('Manuscript/Figure3_Phylogenetic_Drivers.pdf', bbox_inches='tight', dpi=300)
plt.savefig('Manuscript/Figure3_Phylogenetic_Drivers.png', bbox_inches='tight', dpi=300)
print("✓ Saved: Manuscript/Figure3_Phylogenetic_Drivers.pdf")

print("\n" + "="*70)
print("ALL FIGURES GENERATED SUCCESSFULLY")
print("="*70)
print("Check the Manuscript/ folder for:")
print("  - Figure1_Dataset_Overview.pdf")
print("  - Figure2_Metabolic_Divergence.pdf")
print("  - Figure3_Phylogenetic_Drivers.pdf")
