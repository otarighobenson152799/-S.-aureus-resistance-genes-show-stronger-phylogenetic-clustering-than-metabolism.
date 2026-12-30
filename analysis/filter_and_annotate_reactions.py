#!/usr/bin/env python3
"""
Filter out non-metabolic reactions and annotate with BiGG pathway information
"""

import pandas as pd
import re

def is_metabolic_reaction(rxn_id):
    """
    Filter out:
    - AMR reactions (AMANK, etc.)
    - Transport reactions (tpp, tex, cpp, etc.)
    - Gap-filling artifacts (meta_R_ prefix often indicates these)
    - Exchange reactions (EX_)
    """
    rxn_lower = rxn_id.lower()
    
    # Remove meta_R_ prefix for analysis
    clean_id = rxn_id.replace('meta_R_', '')
    
    # Exclude patterns
    exclude_patterns = [
        r'amank', r'amikacin',  # AMR
        r'ex_', r'exchange',     # Exchange reactions
        r'tpp$', r'tex$', r'cpp$', r't_',  # Transport
        r'biomass',              # Biomass reactions
    ]
    
    for pattern in exclude_patterns:
        if re.search(pattern, clean_id, re.IGNORECASE):
            return False
    
    return True

def annotate_reactions(results_file, output_file):
    """Load results, filter, and add annotations"""
    df = pd.read_csv(results_file, sep='\t')
    
    # Filter to metabolic reactions only
    df['is_metabolic'] = df['reaction'].apply(is_metabolic_reaction)
    df_meta = df[df['is_metabolic']].copy()
    
    print(f"Original reactions: {len(df)}")
    print(f"Metabolic reactions: {len(df_meta)}")
    print(f"Filtered out: {len(df) - len(df_meta)}")
    
    # Save filtered results
    df_meta.to_csv(output_file, sep='\t', index=False)
    print(f"\n✓ Filtered results saved to {output_file}")
    
    return df_meta

def main():
    print("="*70)
    print("Filtering MRSA vs MSSA results")
    print("="*70)
    mrsa_meta = annotate_reactions(
        'results/mrsa_vs_mssa_metabolic_divergence.tsv',
        'results/mrsa_vs_mssa_metabolic_filtered.tsv'
    )
    
    # Show top metabolic reactions
    sig_mrsa = mrsa_meta[(mrsa_meta['p_adjusted'] < 0.05) & (mrsa_meta['odds_ratio'] > 1)]
    sig_mssa = mrsa_meta[(mrsa_meta['p_adjusted'] < 0.05) & (mrsa_meta['odds_ratio'] < 1)]
    
    print(f"\nAfter filtering:")
    print(f"  Enriched in MRSA: {len(sig_mrsa)}")
    print(f"  Enriched in MSSA: {len(sig_mssa)}")
    
    if len(sig_mrsa) > 0:
        print(f"\nTop 10 metabolic reactions enriched in MRSA:")
        print(sig_mrsa.head(10)[['reaction', 'MRSA_prevalence', 'MSSA_prevalence', 'odds_ratio']].to_string(index=False))
    
    print("\n" + "="*70)
    print("Filtering MecC vs MecA results")
    print("="*70)
    mecc_meta = annotate_reactions(
        'results/mecc_vs_meca_metabolic_divergence.tsv',
        'results/mecc_vs_meca_metabolic_filtered.tsv'
    )
    
    sig_mecc = mecc_meta[(mecc_meta['p_adjusted'] < 0.05) & (mecc_meta['odds_ratio'] > 1)]
    sig_meca = mecc_meta[(mecc_meta['p_adjusted'] < 0.05) & (mecc_meta['odds_ratio'] < 1)]
    
    print(f"\nAfter filtering:")
    print(f"  Enriched in MecC: {len(sig_mecc)}")
    print(f"  Enriched in MecA: {len(sig_meca)}")

if __name__ == '__main__':
    main()
