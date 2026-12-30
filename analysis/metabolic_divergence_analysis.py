#!/usr/bin/env python3
"""
Metabolic Divergence Analysis: MRSA vs MSSA and MecC vs MecA
"""

import pandas as pd
import numpy as np
from scipy import stats
import re

def benjamini_hochberg(p_values):
    """Manual Benjamini-Hochberg FDR correction"""
    n = len(p_values)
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

def extract_accession(genome_id):
    """Extract bare accession like GCA_000189435.3 from full ID"""
    match = re.search(r'(GC[AF]_\d+\.\d+)', genome_id)
    return match.group(1) if match else genome_id

def load_data():
    """Load and normalize IDs"""
    print("Loading reaction presence/absence matrix...")
    rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
    print(f"  Raw: {rxn_df.shape[0]} genomes × {rxn_df.shape[1]} reactions")
    
    # Normalize reaction matrix IDs to bare accessions
    rxn_df.index = [extract_accession(x) for x in rxn_df.index]
    # Handle duplicates (shouldn't exist, but just in case)
    rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]
    print(f"  After ID normalization: {rxn_df.shape[0]} genomes")
    
    print("Loading AMR data...")
    amr_df = pd.read_csv('results/amrfinder_presence_absence_qc3699_bare.tsv', sep='\t', index_col=0)
    print(f"  AMR matrix: {amr_df.shape[0]} genomes × {amr_df.shape[1]} AMR genes")
    
    # Find common genomes
    common_genomes = rxn_df.index.intersection(amr_df.index)
    print(f"  Common genomes: {len(common_genomes)}")
    
    if len(common_genomes) == 0:
        print("\nERROR: No common genomes found!")
        print("  Sample reaction IDs:", list(rxn_df.index[:3]))
        print("  Sample AMR IDs:", list(amr_df.index[:3]))
        return None, None
    
    rxn_df = rxn_df.loc[common_genomes]
    amr_df = amr_df.loc[common_genomes]
    
    return rxn_df, amr_df

def compare_groups(rxn_df, group1_mask, group2_mask, group1_name, group2_name, output_file):
    """Generic comparison function"""
    print(f"\n{'='*70}")
    print(f"ANALYSIS: {group1_name} vs {group2_name}")
    print(f"{'='*70}")
    
    n1 = group1_mask.sum()
    n2 = group2_mask.sum()
    print(f"  {group1_name}: {n1} genomes")
    print(f"  {group2_name}: {n2} genomes")
    
    if n1 == 0 or n2 == 0:
        print("ERROR: One or both groups are empty!")
        return None
    
    if min(n1, n2) < 5:
        print(f"WARNING: Small group size ({min(n1, n2)}) - results may not be robust")
    
    results = []
    for rxn in rxn_df.columns:
        g1_present = int(rxn_df.loc[group1_mask, rxn].sum())
        g1_absent = n1 - g1_present
        g2_present = int(rxn_df.loc[group2_mask, rxn].sum())
        g2_absent = n2 - g2_present
        
        contingency = [[g1_present, g1_absent], [g2_present, g2_absent]]
        odds_ratio, p_value = stats.fisher_exact(contingency)
        
        results.append({
            'reaction': rxn,
            f'{group1_name}_present': g1_present,
            f'{group1_name}_absent': g1_absent,
            f'{group1_name}_prevalence': g1_present / n1,
            f'{group2_name}_present': g2_present,
            f'{group2_name}_absent': g2_absent,
            f'{group2_name}_prevalence': g2_present / n2,
            'odds_ratio': odds_ratio,
            'p_value': p_value
        })
    
    results_df = pd.DataFrame(results)
    results_df['p_adjusted'] = benjamini_hochberg(results_df['p_value'].values)
    results_df = results_df.sort_values('p_value')
    
    results_df.to_csv(output_file, sep='\t', index=False)
    print(f"\n✓ Results saved to {output_file}")
    
    sig_g1 = results_df[(results_df['p_adjusted'] < 0.05) & (results_df['odds_ratio'] > 1)]
    sig_g2 = results_df[(results_df['p_adjusted'] < 0.05) & (results_df['odds_ratio'] < 1)]
    
    print(f"\n  Significant reactions (FDR < 0.05):")
    print(f"    Enriched in {group1_name}: {len(sig_g1)}")
    print(f"    Enriched in {group2_name}: {len(sig_g2)}")
    
    if len(sig_g1) > 0:
        print(f"\n  Top 10 reactions enriched in {group1_name}:")
        cols = ['reaction', f'{group1_name}_prevalence', f'{group2_name}_prevalence', 'odds_ratio', 'p_adjusted']
        print(sig_g1.head(10)[cols].to_string(index=False, float_format=lambda x: f'{x:.4f}'))
    
    if len(sig_g2) > 0:
        print(f"\n  Top 10 reactions enriched in {group2_name}:")
        cols = ['reaction', f'{group1_name}_prevalence', f'{group2_name}_prevalence', 'odds_ratio', 'p_adjusted']
        print(sig_g2.head(10)[cols].to_string(index=False, float_format=lambda x: f'{x:.4f}'))
    
    return results_df

def main():
    rxn_df, amr_df = load_data()
    if rxn_df is None:
        return
    
    # Analysis 1: MRSA vs MSSA
    mrsa_mask = amr_df['mecA'] == 1
    mssa_mask = amr_df['mecA'] == 0
    mrsa_results = compare_groups(rxn_df, mrsa_mask, mssa_mask, 'MRSA', 'MSSA', 
                                   'results/mrsa_vs_mssa_metabolic_divergence.tsv')
    
    # Analysis 2: MecC vs MecA
    mecc_mask = amr_df['mecC'] == 1
    mecA_mask = amr_df['mecA'] == 1
    mecc_results = compare_groups(rxn_df, mecc_mask, mecA_mask, 'MecC', 'MecA',
                                   'results/mecc_vs_meca_metabolic_divergence.tsv')
    
    print("\n" + "="*70)
    print("ANALYSIS COMPLETE")
    print("="*70)

if __name__ == '__main__':
    main()
