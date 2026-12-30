#!/usr/bin/env python3
"""
Extract reaction presence/absence matrix from CarveMe metabolic models.
Input: 3,699 SBML XML files in results/metabolic_models/
Output: results/reaction_presence_absence.tsv (3699 rows × ~1600 columns)
"""

import os
import glob
import csv
from multiprocessing import Pool
from collections import defaultdict
import sys

def extract_reactions_from_model(xml_file):
    """Extract list of reactions from a single SBML model."""
    try:
        # Parse genome ID from filename
        genome_id = os.path.basename(xml_file).replace('.xml', '')
        
        # Read XML and extract reaction IDs
        reactions = set()
        with open(xml_file, 'r') as f:
            in_reaction = False
            for line in f:
                if '<reaction ' in line and 'id="' in line:
                    # Extract reaction ID
                    start = line.find('id="') + 4
                    end = line.find('"', start)
                    rxn_id = line[start:end]
                    reactions.add(rxn_id)
        
        return (genome_id, reactions)
    except Exception as e:
        print(f"Error processing {xml_file}: {e}", file=sys.stderr)
        return (None, set())

def main():
    # Find all model files
    model_files = sorted(glob.glob('results/metabolic_models/*.xml'))
    print(f"Found {len(model_files)} metabolic models")
    
    # Extract reactions in parallel
    print("Extracting reactions (this will take 5-10 minutes)...")
    with Pool(8) as pool:
        results = pool.map(extract_reactions_from_model, model_files, chunksize=50)
    
    # Filter out failed extractions
    results = [(gid, rxns) for gid, rxns in results if gid is not None]
    print(f"Successfully processed {len(results)} models")
    
    # Build union of all reactions
    all_reactions = set()
    for gid, rxns in results:
        all_reactions.update(rxns)
    all_reactions = sorted(all_reactions)
    print(f"Total unique reactions across all models: {len(all_reactions)}")
    
    # Write presence/absence matrix
    output_file = 'results/reaction_presence_absence.tsv'
    print(f"Writing matrix to {output_file}...")
    
    with open(output_file, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        
        # Header: genome_id, reaction1, reaction2, ...
        writer.writerow(['genome_id'] + all_reactions)
        
        # Data rows: genome_id, 1/0, 1/0, ...
        for genome_id, reactions in results:
            row = [genome_id]
            for rxn in all_reactions:
                row.append(1 if rxn in reactions else 0)
            writer.writerow(row)
    
    print(f"✓ Done! Matrix written to {output_file}")
    print(f"  Dimensions: {len(results)} genomes × {len(all_reactions)} reactions")

if __name__ == '__main__':
    main()
