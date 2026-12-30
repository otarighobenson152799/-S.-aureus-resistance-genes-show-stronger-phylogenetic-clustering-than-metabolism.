#!/usr/bin/env python3
import pandas as pd
import numpy as np

# Load fixed results
df = pd.read_csv('results/metabolic_reactions_phylo_signal_FIXED.tsv', sep='\t')

# Load directions
mrsa_df = pd.read_csv('results/mrsa_vs_mssa_metabolic_filtered.tsv', sep='\t')
sig_mrsa = set(mrsa_df[(mrsa_df['p_adjusted'] < 0.05) & (mrsa_df['odds_ratio'] > 1)]['reaction'])
sig_mssa = set(mrsa_df[(mrsa_df['p_adjusted'] < 0.05) & (mrsa_df['odds_ratio'] < 1)]['reaction'])

df['direction'] = df['reaction'].apply(lambda x: 'MRSA-enriched' if x in sig_mrsa else ('MSSA-enriched' if x in sig_mssa else 'Unknown'))

# Categorize
df['signal_type'] = df['p_brownian'].apply(
    lambda x: 'Clonal' if pd.notna(x) and x > 0.5 else 'HGT-associated'
)

print("="*70)
print("PHYLOGENETIC SIGNAL OF METABOLIC REACTIONS (FIXED)")
print("="*70)
print(f"\nTested {len(df)} reactions")
print(f"  Clonal (p_brownian > 0.5): {(df['signal_type']=='Clonal').sum()}")
print(f"  HGT-associated: {(df['signal_type']=='HGT-associated').sum()}")

# Top clonal
clonal = df[df['signal_type']=='Clonal'].sort_values('D')
if len(clonal) > 0:
    print(f"\nTop CLONAL reactions (lineage markers):")
    print(clonal[['reaction', 'D', 'p_brownian', 'direction']].head(10).to_string(index=False))

# Top HGT
hgt = df[df['signal_type']=='HGT-associated'].sort_values('D', ascending=False)
if len(hgt) > 0:
    print(f"\nTop HGT-ASSOCIATED reactions (mobile elements):")
    print(hgt[['reaction', 'D', 'p_brownian', 'direction']].head(10).to_string(index=False))

# Save merged results
df.to_csv('results/metabolic_reactions_phylo_signal_FINAL.tsv', sep='\t', index=False)
print(f"\n✓ Saved to results/metabolic_reactions_phylo_signal_FINAL.tsv")
