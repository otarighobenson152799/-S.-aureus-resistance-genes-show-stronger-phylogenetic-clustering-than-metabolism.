#!/usr/bin/env python3
"""
Cross-reference metabolic divergence with phylogenetic signal of AMR genes
"""

import pandas as pd
import re

def extract_accession(genome_id):
    """Extract bare accession from full ID"""
    match = re.search(r'(GC[AF]_\d+\.\d+)', genome_id)
    return match.group(1) if match else genome_id

def main():
    # Load phylogenetic signal results
    print("Loading phylogenetic signal data...")
    phylo_df = pd.read_csv('results/fritz_purvis_D_all_amr_v2.tsv', sep='\t')
    print(f"  {len(phylo_df)} AMR genes with D-statistics")
    
    # Load metabolic divergence results
    print("Loading metabolic divergence data...")
    mrsa_df = pd.read_csv('results/mrsa_vs_mssa_metabolic_filtered.tsv', sep='\t')
    sig_mrsa = mrsa_df[(mrsa_df['p_adjusted'] < 0.05) & (mrsa_df['odds_ratio'] > 1)]
    sig_mssa = mrsa_df[(mrsa_df['p_adjusted'] < 0.05) & (mrsa_df['odds_ratio'] < 1)]
    
    print(f"  {len(sig_mrsa)} reactions enriched in MRSA")
    print(f"  {len(sig_mssa)} reactions enriched in MSSA")
    
    # Load reaction presence/absence matrix
    print("Loading reaction matrix...")
    rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
    rxn_df.index = [extract_accession(x) for x in rxn_df.index]
    rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]
    
    # Load AMR matrix
    amr_df = pd.read_csv('results/amrfinder_presence_absence_qc3699_bare.tsv', sep='\t', index_col=0)
    
    # For each significant metabolic reaction, calculate correlation with AMR genes
    print("\nAnalyzing co-occurrence patterns...")
    
    results = []
    
    # Test a subset of reactions (to keep runtime reasonable)
    test_reactions = list(sig_mrsa['reaction'].head(50)) + list(sig_mssa['reaction'].head(50))
    
    for rxn in test_reactions:
        if rxn not in rxn_df.columns:
            continue
        
        rxn_vector = rxn_df[rxn].values
        
        # Skip if no variation
        if rxn_vector.sum() == 0 or rxn_vector.sum() == len(rxn_vector):
            continue
        
        # Calculate correlation with each AMR gene
        for _, amr_row in phylo_df.iterrows():
            amr_gene = amr_row['gene']
            if amr_gene not in amr_df.columns:
                continue
            
            amr_vector = amr_df[amr_gene].values
            
            # Skip if no variation
            if amr_vector.sum() == 0 or amr_vector.sum() == len(amr_vector):
                continue
            
            # Calculate Jaccard similarity
            intersection = sum((rxn_vector == 1) & (amr_vector == 1))
            union = sum((rxn_vector == 1) | (amr_vector == 1))
            jaccard = intersection / union if union > 0 else 0
            
            # Only record if there's meaningful overlap
            if jaccard > 0.1:
                results.append({
                    'reaction': rxn,
                    'amr_gene': amr_gene,
                    'jaccard_similarity': jaccard,
                    'amr_D': amr_row['D'],
                    'amr_p_brownian': amr_row['p_brownian'],
                    'metabolic_direction': 'MRSA-enriched' if rxn in sig_mrsa['reaction'].values else 'MSSA-enriched'
                })
    
    results_df = pd.DataFrame(results)
    
    if len(results_df) > 0:
        # Sort by Jaccard similarity
        results_df = results_df.sort_values('jaccard_similarity', ascending=False)
        
        # Save results
        results_df.to_csv('results/metabolic_amr_cooccurrence.tsv', sep='\t', index=False)
        
        print(f"\n✓ Results saved to results/metabolic_amr_cooccurrence.tsv")
        print(f"  {len(results_df)} reaction-AMR gene pairs with Jaccard > 0.1")
        
        # Summary
        print("\n  Top 10 reaction-AMR gene associations:")
        print(results_df.head(10)[['reaction', 'amr_gene', 'jaccard_similarity', 'amr_D', 'metabolic_direction']].to_string(index=False))
        
        # Interpretation
        print("\n" + "="*70)
        print("INTERPRETATION:")
        print("="*70)
        print("\nReactions associated with AMR genes that have:")
        print("  - D ≈ 0, high p_brownian: Lineage markers (clonal structure)")
        print("  - D ≈ 1, low p_brownian: Potential co-selection with mobile elements")
        print("\nThis helps distinguish:")
        print("  1. Metabolic adaptations that evolved WITH methicillin resistance")
        print("  2. Metabolic traits that just track with successful MRSA lineages")
    else:
        print("\n⚠️  No strong co-occurrence patterns found (Jaccard > 0.1)")
        print("This suggests metabolic divergence is NOT strongly linked to AMR gene presence.")

if __name__ == '__main__':
    main()
