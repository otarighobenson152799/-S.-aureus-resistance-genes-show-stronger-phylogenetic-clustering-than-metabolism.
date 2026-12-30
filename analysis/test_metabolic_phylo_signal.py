#!/usr/bin/env python3
"""
Test phylogenetic clustering of metabolic reactions using Fritz Purvis D
This determines if metabolic reactions are clonal (lineage-specific) or HGT-associated
"""

import pandas as pd
import numpy as np
import re
import subprocess
import os
import sys

def extract_accession(genome_id):
    match = re.search(r'(GC[AF]_\d+\.\d+)', genome_id)
    return match.group(1) if match else genome_id

def create_r_script_for_reaction(rxn_name, rxn_vector, genome_ids, output_r_file):
    """Create an R script to test one reaction's phylogenetic signal"""
    
    # Create temporary data file
    temp_data_file = f"results/temp_{rxn_name.replace('meta_R_', '')}_data.tsv"
    with open(temp_data_file, 'w') as f:
        f.write("genome\ttrait\n")
        for gid, val in zip(genome_ids, rxn_vector):
            f.write(f"{gid}\t{val}\n")
    
    # Create R script
    r_script = f"""
library(caper)
library(ape)
library(phytools)

# Load tree
tree <- read.tree("results/veryfasttree_core414.nwk")
bare <- function(x) sub("^((GC[AF]_[0-9]+\\\\.[0-9]+)).*", "\\\\1", x)
tree$tip.label <- bare(tree$tip.label)
tree$node.label <- NULL
tree <- midpoint.root(tree)
tree <- multi2di(tree)

if(any(is.na(tree$edge.length) | tree$edge.length <= 0)) {{
    tree$edge.length[is.na(tree$edge.length) | tree$edge.length <= 0] <- 1e-6
}}

# Load trait data
trait_df <- read.delim("{temp_data_file}", check.names=FALSE)
common <- intersect(tree$tip.label, trait_df$genome)
trait_df <- trait_df[trait_df$genome %in% common, ]
tree <- keep.tip(tree, common)

# Check if trait has variation
if(sum(trait_df$trait) == 0 || sum(trait_df$trait) == length(trait_df$trait)) {{
    cat("NO_VARIATION\\n")
    quit(save="no")
}}

# Run phylo.d
set.seed(42)
d_obj <- phylo.d(data=trait_df, phy=tree, names.col=genome, binvar=trait, permut=100)

# Extract results
txt <- capture.output(print(d_obj))
d_line <- grep("Estimated D", txt, value=TRUE)
rand_line <- grep("random", txt, ignore.case=TRUE, value=TRUE)
brown_line <- grep("Brownian", txt, ignore.case=TRUE, value=TRUE)

D_val <- if(length(d_line) > 0) as.numeric(sub(".*:[[:space:]]*", "", d_line[1])) else NA
p_random <- if(length(rand_line) > 0) as.numeric(sub(".*:[[:space:]]*", "", rand_line[1])) else NA
p_brownian <- if(length(brown_line) > 0) as.numeric(sub(".*:[[:space:]]*", "", brown_line[1])) else NA

cat(sprintf("{rxn_name}\\t{{}}\\t{{}}\\t{{}}\\t{{}}\\t{{}}\\n",
    sum(trait_df$trait),
    sum(trait_df$trait == 0),
    D_val,
    p_random,
    p_brownian))
"""
    
    with open(output_r_file, 'w') as f:
        f.write(r_script)
    
    return temp_data_file

def main():
    print("="*70)
    print("Testing Phylogenetic Signal of Metabolic Reactions")
    print("="*70)
    
    # Load reaction matrix
    print("\nLoading reaction matrix...")
    rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
    rxn_df.index = [extract_accession(x) for x in rxn_df.index]
    rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]
    print(f"  {rxn_df.shape[0]} genomes × {rxn_df.shape[1]} reactions")
    
    # Load divergence results to get top reactions
    print("Loading metabolic divergence results...")
    mrsa_df = pd.read_csv('results/mrsa_vs_mssa_metabolic_filtered.tsv', sep='\t')
    
    # Get top 20 MRSA-enriched and top 20 MSSA-enriched
    sig_mrsa = mrsa_df[(mrsa_df['p_adjusted'] < 0.05) & (mrsa_df['odds_ratio'] > 1)]
    sig_mssa = mrsa_df[(mrsa_df['p_adjusted'] < 0.05) & (mrsa_df['odds_ratio'] < 1)]
    
    top_mrsa = sig_mrsa.sort_values('odds_ratio', ascending=False).head(20)['reaction'].tolist()
    top_mssa = sig_mssa.sort_values('odds_ratio', ascending=True).head(20)['reaction'].tolist()
    
    top_reactions = top_mrsa + top_mssa
    print(f"  Testing {len(top_reactions)} reactions (20 MRSA-enriched + 20 MSSA-enriched)")
    
    # Create output file
    output_file = 'results/metabolic_reactions_phylo_signal.tsv'
    with open(output_file, 'w') as f:
        f.write("reaction\tn_present\tn_absent\tD\tp_random\tp_brownian\tdirection\n")
    
    # Test each reaction
    genome_ids = rxn_df.index.tolist()
    
    for i, rxn in enumerate(top_reactions):
        if rxn not in rxn_df.columns:
            print(f"  Skipping {rxn} (not in matrix)")
            continue
        
        print(f"\rTesting {i+1}/{len(top_reactions)}: {rxn}", end='', flush=True)
        
        rxn_vector = rxn_df[rxn].values
        
        # Skip if no variation
        if rxn_vector.sum() == 0 or rxn_vector.sum() == len(rxn_vector):
            continue
        
        # Determine direction
        direction = 'MRSA-enriched' if rxn in top_mrsa else 'MSSA-enriched'
        
        # Create R script
        r_script_file = f"results/temp_test_{i}.R"
        temp_data_file = create_r_script_for_reaction(rxn, rxn_vector, genome_ids, r_script_file)
        
        # Run R script
        try:
            result = subprocess.run(
                ['Rscript', r_script_file],
                capture_output=True,
                text=True,
                timeout=300  # 5 minute timeout per reaction
            )
            
            output = result.stdout.strip()
            
            if output == "NO_VARIATION":
                continue
            
            # Parse output
            parts = output.split('\t')
            if len(parts) >= 6:
                with open(output_file, 'a') as f:
                    f.write(f"{parts[0]}\t{parts[1]}\t{parts[2]}\t{parts[3]}\t{parts[4]}\t{parts[5]}\t{direction}\n")
            
        except subprocess.TimeoutExpired:
            print(f"\n  Timeout for {rxn}")
        except Exception as e:
            print(f"\n  Error for {rxn}: {e}")
        
        # Cleanup
        if os.path.exists(temp_data_file):
            os.remove(temp_data_file)
        if os.path.exists(r_script_file):
            os.remove(r_script_file)
    
    print(f"\n\n✓ Results saved to {output_file}")
    
    # Load and display results
    results_df = pd.read_csv(output_file, sep='\t')
    
    if len(results_df) > 0:
        print(f"\nTested {len(results_df)} reactions")
        
        # Categorize by phylogenetic signal
        results_df['signal_type'] = results_df['p_brownian'].apply(
            lambda x: 'Clonal' if pd.notna(x) and x > 0.5 else 'HGT-associated'
        )
        
        clonal_count = (results_df['signal_type'] == 'Clonal').sum()
        hgt_count = (results_df['signal_type'] == 'HGT-associated').sum()
        
        print(f"\nPhylogenetic signal distribution:")
        print(f"  Clonal (p_brownian > 0.5): {clonal_count}")
        print(f"  HGT-associated: {hgt_count}")
        
        # Show top clonal reactions
        clonal_reactions = results_df[results_df['signal_type'] == 'Clonal'].sort_values('D')
        if len(clonal_reactions) > 0:
            print(f"\nTop 10 CLONAL metabolic reactions (lineage markers):")
            print(clonal_reactions.head(10)[['reaction', 'D', 'p_brownian', 'direction']].to_string(index=False))
        
        # Show top HGT reactions
        hgt_reactions = results_df[results_df['signal_type'] == 'HGT-associated'].sort_values('D', ascending=False)
        if len(hgt_reactions) > 0:
            print(f"\nTop 10 HGT-ASSOCIATED metabolic reactions (mobile elements):")
            print(hgt_reactions.head(10)[['reaction', 'D', 'p_brownian', 'direction']].to_string(index=False))
        
        # Save categorized results
        results_df.to_csv(output_file, sep='\t', index=False)
    else:
        print("\n⚠️  No results generated")

if __name__ == '__main__':
    main()
