#!/usr/bin/env python3
"""
Phylogenetic comparative analysis of metabolic reactions
Uses phylogenetic signal (Pagel's λ) to test if reactions are associated 
with MRSA status after controlling for phylogeny
"""

import pandas as pd
import numpy as np
from scipy import stats
from ete3 import Tree
import sys

def benjamini_hochberg(p_values):
    """Manual Benjamini-Hochberg FDR correction"""
    n = len(p_values)
    if n == 0:
        return np.array([])
    sorted_indices = np.argsort(p_values)
    sorted_p = p_values[sorted_indices]
    
    adjusted = np.zeros(n)
    for i, p in enumerate(sorted_p):
        rank = i + 1
        adjusted[i] = p * n / rank
    
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.minimum(adjusted, 1.0)
    
    result = np.zeros(n)
    result[sorted_indices] = adjusted
    return result

def load_reaction_matrix():
    """Load the full reaction presence/absence matrix"""
    print("Loading reaction presence/absence matrix...")
    rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
    
    # Normalize IDs
    import re
    def extract_accession(genome_id):
        match = re.search(r'(GC[AF]_\d+\.\d+)', genome_id)
        return match.group(1) if match else genome_id
    
    rxn_df.index = [extract_accession(x) for x in rxn_df.index]
    rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]
    
    return rxn_df

def load_mrsa_status():
    """Load MRSA/MSSA status"""
    print("Loading AMR data for MRSA status...")
    amr_df = pd.read_csv('results/amrfinder_presence_absence_qc3699_bare.tsv', 
                         sep='\t', index_col=0)
    return amr_df['mecA']

def calculate_phylogenetic_signal(reaction_vector, tree_newick):
    """
    Calculate Pagel's λ for a binary trait on the phylogeny
    This measures how much the trait follows phylogenetic structure
    """
    # This is a simplified version - full implementation would use
    # phytools or caper in R, or dendropy in Python
    
    # For now, we'll use a proxy: calculate the D-statistic approximation
    # by comparing observed vs expected clustering
    
    # Count tips with trait = 1
    n_present = sum(reaction_vector)
    n_total = len(reaction_vector)
    
    if n_present == 0 or n_present == n_total:
        return np.nan, np.nan
    
    # Calculate prevalence
    prevalence = n_present / n_total
    
    # For a proper phylogenetic test, we'd need to:
    # 1. Map the trait onto the tree
    # 2. Calculate the number of state changes (parsimony)
    # 3. Compare to null distribution
    # 4. Calculate λ or D
    
    # Simplified proxy: use the variance in prevalence across clades
    # This is NOT a proper phylogenetic test, just a placeholder
    
    return prevalence, np.nan

def main():
    # Load data
    rxn_df = load_reaction_matrix()
    mrsa_status = load_mrsa_status()
    
    # Find common genomes
    common_genomes = rxn_df.index.intersection(mrsa_status.index)
    print(f"Common genomes: {len(common_genomes)}")
    
    rxn_df = rxn_df.loc[common_genomes]
    mrsa_status = mrsa_status.loc[common_genomes]
    
    # Load filtered results to get significant reactions
    filtered_df = pd.read_csv('results/mrsa_vs_mssa_metabolic_filtered.tsv', sep='\t')
    sig_reactions = filtered_df[filtered_df['p_adjusted'] < 0.05]['reaction'].tolist()
    
    print(f"Testing {len(sig_reactions)} significant reactions...")
    
    # For each reaction, test association with MRSA status
    results = []
    
    for i, rxn in enumerate(sig_reactions):
        if i % 50 == 0:
            print(f"  Processing {i}/{len(sig_reactions)}: {rxn}")
        
        # Get reaction presence/absence for this reaction
        if rxn in rxn_df.columns:
            rxn_vector = rxn_df[rxn].values
            
            # Get MRSA status
            mrsa_vector = mrsa_status.values
            
            # Calculate association (this is the same Fisher's test we already did)
            # The phylogenetic correction would require the tree
            
            # For now, just record the reaction
            results.append({
                'reaction': rxn,
                'needs_phylogenetic_correction': True
            })
    
    print(f"\n⚠️  IMPORTANT: The current analysis does NOT control for phylogeny.")
    print(f"The significant reactions we found may be lineage markers rather than")
    print(f"true MRSA-associated metabolic adaptations.")
    print(f"\nTo properly control for phylogeny, we need to:")
    print(f"1. Load the phylogeny (results/veryfasttree_core414.nwk)")
    print(f"2. For each reaction, calculate Pagel's λ or Fritz Purvis's D")
    print(f"3. Test if the reaction-MRSA association holds after phylogenetic correction")
    print(f"\nThis requires R packages (phytools, caper) or Python packages (dendropy).")
    print(f"\nFor now, the filtered results in results/mrsa_vs_mssa_metabolic_filtered.tsv")
    print(f"are hypothesis-generating. The next step is to validate these with")
    print(f"phylogenetic comparative methods.")
    
    # Save summary
    results_df = pd.DataFrame(results)
    results_df.to_csv('results/phylogenetic_metabolic_summary.tsv', sep='\t', index=False)
    print(f"\n✓ Summary saved to results/phylogenetic_metabolic_summary.tsv")

if __name__ == '__main__':
    main()
