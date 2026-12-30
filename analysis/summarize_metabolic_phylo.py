#!/usr/bin/env python3
"""Summarize metabolic reaction phylogenetic signal results"""

import pandas as pd
import numpy as np

# Load results
df = pd.read_csv('results/metabolic_reactions_phylo_signal.tsv', sep='\t')

# Convert numeric columns (coerce errors to NaN)
for col in ['D', 'p_random', 'p_brownian']:
    df[col] = pd.to_numeric(df[col], errors='coerce')

# Categorize by phylogenetic signal
df['signal_type'] = df['p_brownian'].apply(
    lambda x: 'Clonal' if pd.notna(x) and x > 0.5 else 'HGT-associated'
)

print("="*70)
print("PHYLOGENETIC SIGNAL OF METABOLIC REACTIONS")
print("="*70)
print(f"\nTested {len(df)} reactions")

# Summary
clonal_count = (df['signal_type'] == 'Clonal').sum()
hgt_count = (df['signal_type'] == 'HGT-associated').sum()

print(f"\nPhylogenetic signal distribution:")
print(f"  Clonal (p_brownian > 0.5): {clonal_count}")
print(f"  HGT-associated: {hgt_count}")

# Top clonal reactions (lineage markers)
clonal_reactions = df[df['signal_type'] == 'Clonal'].sort_values('D')
if len(clonal_reactions) > 0:
    print(f"\nTop CLONAL metabolic reactions (lineage markers):")
    print(clonal_reactions[['reaction', 'D', 'p_brownian', 'direction']].head(15).to_string(index=False))

# Top HGT reactions (mobile elements)
hgt_reactions = df[df['signal_type'] == 'HGT-associated'].sort_values('D', ascending=False)
if len(hgt_reactions) > 0:
    print(f"\nTop HGT-ASSOCIATED metabolic reactions (mobile elements):")
    print(hgt_reactions[['reaction', 'D', 'p_brownian', 'direction']].head(15).to_string(index=False))

# Save cleaned results
df.to_csv('results/metabolic_reactions_phylo_signal.tsv', sep='\t', index=False)
print(f"\n✓ Cleaned results saved to results/metabolic_reactions_phylo_signal.tsv")

# Cross-reference with AMR gene associations
print("\n" + "="*70)
print("CROSS-REFERENCE WITH AMR GENE CO-OCCURRENCE")
print("="*70)

try:
    cooccur_df = pd.read_csv('results/metabolic_amr_cooccurrence.tsv', sep='\t')
    
    # For each clonal metabolic reaction, show associated AMR genes
    print("\nClonal metabolic reactions and their AMR gene associations:")
    for _, row in clonal_reactions.head(10).iterrows():
        rxn = row['reaction']
        assoc = cooccur_df[cooccur_df['reaction'] == rxn].sort_values('jaccard_similarity', ascending=False)
        if len(assoc) > 0:
            top_amr = assoc.head(3)[['amr_gene', 'jaccard_similarity', 'amr_D']].values
            amr_str = ", ".join([f"{g[0]}(J={g[1]:.2f},D={g[2]:.2f})" for g in top_amr])
            print(f"  {rxn} (D={row['D']:.3f}): {amr_str}")
        else:
            print(f"  {rxn} (D={row['D']:.3f}): No strong AMR associations")
    
    # For each HGT metabolic reaction, show associated AMR genes
    print("\nHGT-associated metabolic reactions and their AMR gene associations:")
    for _, row in hgt_reactions.head(10).iterrows():
        rxn = row['reaction']
        assoc = cooccur_df[cooccur_df['reaction'] == rxn].sort_values('jaccard_similarity', ascending=False)
        if len(assoc) > 0:
            top_amr = assoc.head(3)[['amr_gene', 'jaccard_similarity', 'amr_D']].values
            amr_str = ", ".join([f"{g[0]}(J={g[1]:.2f},D={g[2]:.2f})" for g in top_amr])
            print(f"  {rxn} (D={row['D']:.3f}): {amr_str}")
        else:
            print(f"  {rxn} (D={row['D']:.3f}): No strong AMR associations")

except FileNotFoundError:
    print("  (co-occurrence file not found, skipping)")

