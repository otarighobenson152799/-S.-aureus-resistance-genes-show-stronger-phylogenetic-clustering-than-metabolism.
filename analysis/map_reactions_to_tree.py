#!/usr/bin/env python3
"""
Map metabolic reactions onto the phylogeny to identify clustering patterns
"""

import pandas as pd
import re
from collections import defaultdict

def extract_accession(genome_id):
    match = re.search(r'(GC[AF]_\d+\.\d+)', genome_id)
    return match.group(1) if match else genome_id

def main():
    # Load reaction matrix
    print("Loading reaction matrix...")
    rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
    rxn_df.index = [extract_accession(x) for x in rxn_df.index]
    rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]
    
    # Load co-occurrence results
    print("Loading co-occurrence data...")
    cooccur_df = pd.read_csv('results/metabolic_amr_cooccurrence.tsv', sep='\t')
    
    # Get top reactions (highest Jaccard)
    top_reactions = cooccur_df.groupby('reaction')['jaccard_similarity'].max().sort_values(ascending=False).head(20)
    
    print(f"\nAnalyzing {len(top_reactions)} top metabolic reactions...")
    
    # For each reaction, calculate prevalence and distribution
    results = []
    for rxn in top_reactions.index:
        if rxn not in rxn_df.columns:
            continue
        
        rxn_vector = rxn_df[rxn]
        n_present = rxn_vector.sum()
        n_total = len(rxn_vector)
        prevalence = n_present / n_total
        
        # Get associated AMR genes
        associated_amr = cooccur_df[cooccur_df['reaction'] == rxn].sort_values('jaccard_similarity', ascending=False)
        
        results.append({
            'reaction': rxn,
            'prevalence': prevalence,
            'n_genomes': n_present,
            'top_amr_gene': associated_amr.iloc[0]['amr_gene'] if len(associated_amr) > 0 else 'None',
            'top_jaccard': associated_amr.iloc[0]['jaccard_similarity'] if len(associated_amr) > 0 else 0,
            'amr_D': associated_amr.iloc[0]['amr_D'] if len(associated_amr) > 0 else 'NA'
        })
    
    results_df = pd.DataFrame(results)
    results_df.to_csv('results/top_metabolic_reactions_summary.tsv', sep='\t', index=False)
    
    print("\n✓ Summary saved to results/top_metabolic_reactions_summary.tsv")
    print("\nTop 10 metabolic reactions and their AMR associations:")
    print(results_df.head(10).to_string(index=False))
    
    # Generate iTOL-compatible metadata files for tree visualization
    print("\n\nGenerating iTOL metadata files for tree visualization...")
    
    # Create a color strip for each top reaction
    for i, rxn in enumerate(top_reactions.index[:5]):  # Top 5 reactions
        if rxn not in rxn_df.columns:
            continue
        
        # iTOL format: ID\tCOLOR\tLABEL
        with open(f'resuits/itol_{rxn.replace("meta_R_", "")}.txt', 'w') as f:
            f.write("DATASET_COLORSTRIP\n")
            f.write("SEPARATOR TAB\n")
            f.write(f"DATASET_LABEL\t{rxn}\n")
            f.write("COLOR\t#FF0000\n")  # Red for presence
            f.write("\nDATA\n")
            
            for genome_id, present in rxn_df[rxn].items():
                if present == 1:
                    f.write(f"{genome_id}\t#FF0000\t+\n")
        
        print(f"  Created itol_{rxn.replace('meta_R_', '')}.txt")
    
    print("\n✓ iTOL files created in results/")
    print("  Upload these to iTOL along with your tree to visualize reaction distribution")

if __name__ == '__main__':
    main()
