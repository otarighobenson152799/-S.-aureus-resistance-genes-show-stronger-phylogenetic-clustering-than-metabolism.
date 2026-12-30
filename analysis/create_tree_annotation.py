#!/usr/bin/env python3
"""
Create tree visualization with metabolic reaction annotations
Generates iTOL-compatible files and a static matplotlib figure
"""

import pandas as pd
import numpy as np
import re
from collections import defaultdict

def extract_accession(genome_id):
    match = re.search(r'(GC[AF]_\d+\.\d+)', genome_id)
    return match.group(1) if match else genome_id

def create_itol_files():
    """Create iTOL-compatible metadata files"""
    print("Creating iTOL metadata files...")
    
    # Load reaction matrix
    rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
    rxn_df.index = [extract_accession(x) for x in rxn_df.index]
    rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]
    
    # Load phylogenetic signal results
    phylo_file = 'results/metabolic_reactions_phylo_signal.tsv'
    if not os.path.exists(phylo_file):
        print("  Warning: Phylogenetic signal results not found. Run test_metabolic_phylo_signal.py first.")
        return
    
    phylo_df = pd.read_csv(phylo_file, sep='\t')
    
    # Get top reactions by D-statistic (most clonal and most HGT)
    phylo_df['signal_type'] = phylo_df['p_brownian'].apply(
        lambda x: 'Clonal' if pd.notna(x) and x > 0.5 else 'HGT-associated'
    )
    
    # Top 5 clonal and top 5 HGT
    top_clonal = phylo_df[phylo_df['signal_type'] == 'Clonal'].sort_values('D').head(5)
    top_hgt = phylo_df[phylo_df['signal_type'] == 'HGT-associated'].sort_values('D', ascending=False).head(5)
    
    top_reactions = pd.concat([top_clonal, top_hgt])
    
    print(f"  Creating iTOL files for {len(top_reactions)} reactions")
    
    # Create iTOL dataset files
    for idx, row in top_reactions.iterrows():
        rxn = row['reaction']
        if rxn not in rxn_df.columns:
            continue
        
        signal_type = row['signal_type']
        color = '#2166AC' if signal_type == 'Clonal' else '#B2182B'
        
        # iTOL format: DATASET_COLORSTRIP
        safe_name = rxn.replace('meta_R_', '').replace('/', '_')
        itol_file = f'results/itol_{safe_name}.txt'
        
        with open(itol_file, 'w') as f:
            f.write("DATASET_COLORSTRIP\n")
            f.write("SEPARATOR TAB\n")
            f.write(f"DATASET_LABEL\t{rxn}\n")
            f.write(f"COLOR\t{color}\n")
            f.write("SHOW_INTERNAL\t0\n")
            f.write("WIDTH\t100\n")
            f.write("\nDATA\n")
            
            for genome_id, present in rxn_df[rxn].items():
                if present == 1:
                    f.write(f"{genome_id}\t{color}\t+\n")
        
        print(f"    Created {itol_file}")
    
    # Create master iTOL instructions file
    with open('results/itol_instructions.txt', 'w') as f:
        f.write("iTOL Upload Instructions\n")
        f.write("="*50 + "\n\n")
        f.write("1. Go to https://itol.embl.de/ and upload your tree:\n")
        f.write("   results/veryfasttree_core414.nwk\n\n")
        f.write("2. Upload each iTOL dataset file:\n")
        for idx, row in top_reactions.iterrows():
            rxn = row['reaction']
            safe_name = rxn.replace('meta_R_', '').replace('/', '_')
            f.write(f"   - results/itol_{safe_name}.txt\n")
        f.write("\n3. Each file will add a color strip showing reaction presence/absence\n")
        f.write("   Blue = Clonal (lineage marker)\n")
        f.write("   Red = HGT-associated (mobile element)\n")
    
    print(f"  Created results/itol_instructions.txt")

def create_static_figure():
    """Create a static matplotlib figure showing tree + reaction heatmap"""
    print("\nCreating static tree figure...")
    
    try:
        from ete3 import Tree, TreeStyle, NodeStyle, TextFace
        has_ete3 = True
    except ImportError:
        has_ete3 = False
        print("  ete3 not available, creating simplified figure with matplotlib")
    
    import matplotlib.pyplot as plt
    import matplotlib
    matplotlib.use('Agg')
    
    # Load data
    rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
    rxn_df.index = [extract_accession(x) for x in rxn_df.index]
    rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]
    
    phylo_df = pd.read_csv('results/metabolic_reactions_phylo_signal.tsv', sep='\t')
    phylo_df['signal_type'] = phylo_df['p_brownian'].apply(
        lambda x: 'Clonal' if pd.notna(x) and x > 0.5 else 'HGT-associated'
    )
    
    # Get top 10 reactions
    top_reactions = phylo_df.sort_values('D').head(10)['reaction'].tolist()
    
    if has_ete3:
        # Load tree
        tree = Tree("results/veryfasttree_core414.nwk", format=1)
        
        # Clean tip labels
        for leaf in tree:
            match = re.search(r'(GC[AF]_\d+\.\d+)', leaf.name)
            if match:
                leaf.name = match.group(1)
        
        # Create tree style
        ts = TreeStyle()
        ts.show_leaf_name = False
        ts.show_branch_length = False
        ts.show_branch_support = False
        
        # Add reaction heatmap
        for rxn in top_reactions[:5]:  # Top 5 to avoid crowding
            if rxn not in rxn_df.columns:
                continue
            
            safe_name = rxn.replace('meta_R_', '').replace('/', '_')
            
            for leaf in tree:
                if leaf.name in rxn_df.index:
                    present = rxn_df.loc[leaf.name, rxn]
                    if present == 1:
                        # Add colored circle
                        nstyle = NodeStyle()
                        nstyle["fgcolor"] = "#B2182B"
                        nstyle["size"] = 3
                        leaf.set_style(nstyle)
        
        # Render tree
        tree.render("results/tree_with_reactions.pdf", tree_style=ts, w=800)
        print("  Saved: results/tree_with_reactions.pdf")
    else:
        # Simplified matplotlib figure
        fig, ax = plt.subplots(figsize=(12, 8))
        
        # Create a summary table instead of full tree
        summary_data = []
        for rxn in top_reactions:
            if rxn not in rxn_df.columns:
                continue
            
            n_present = rxn_df[rxn].sum()
            prevalence = n_present / len(rxn_df)
            
            phylo_row = phylo_df[phylo_df['reaction'] == rxn]
            if len(phylo_row) > 0:
                D = phylo_row.iloc[0]['D']
                signal = phylo_row.iloc[0]['signal_type']
            else:
                D = np.nan
                signal = 'Unknown'
            
            summary_data.append({
                'reaction': rxn,
                'prevalence': prevalence,
                'n_genomes': n_present,
                'D_statistic': D,
                'signal_type': signal
            })
        
        summary_df = pd.DataFrame(summary_data)
        summary_df = summary_df.sort_values('D_statistic')
        
        # Create heatmap-style table
        ax.axis('tight')
        ax.axis('off')
        
        table_data = []
        for _, row in summary_df.iterrows():
            table_data.append([
                row['reaction'],
                f"{row['prevalence']:.1%}",
                str(row['n_genomes']),
                f"{row['D_statistic']:.3f}" if pd.notna(row['D_statistic']) else 'NA',
                row['signal_type']
            ])
        
        table = ax.table(cellText=table_data,
                        colLabels=['Reaction', 'Prevalence', 'N Genomes', 'D-statistic', 'Signal Type'],
                        cellLoc='center',
                        loc='center')
        
        table.auto_set_font_size(False)
        table.set_fontsize(9)
        table.scale(1, 1.5)
        
        # Color header
        for i in range(5):
            table[0, i].set_facecolor('#4472C4')
            table[0, i].set_text_props(color='white', weight='bold')
        
        # Color rows by signal type
        for i, row in enumerate(summary_df.itertuples(), 1):
            color = '#2166AC' if row.signal_type == 'Clonal' else '#B2182B'
            for j in range(5):
                table[i, j].set_facecolor(color)
                table[i, j].set_text_props(color='white')
        
        ax.set_title('Top 10 Metabolic Reactions by Phylogenetic Signal\n(Clonal = Lineage Markers, HGT = Mobile Elements)',
                    fontsize=12, fontweight='bold', pad=20)
        
        plt.tight_layout()
        plt.savefig('results/metabolic_reactions_summary_table.pdf')
        plt.savefig('results/metabolic_reactions_summary_table.png')
        print("  Saved: results/metabolic_reactions_summary_table.pdf/png")
    
    plt.close()

if __name__ == '__main__':
    import os
    
    print("="*70)
    print("Creating Tree Annotations for Metabolic Reactions")
    print("="*70)
    
    create_itol_files()
    create_static_figure()
    
    print("\n✓ All tree annotation files created")
    print("\nNext steps:")
    print("  1. Review results/itol_instructions.txt for iTOL upload guide")
    print("  2. Open results/metabolic_reactions_summary_table.png to see the summary")
    print("  3. Upload tree + iTOL files to iTOL for interactive exploration")
