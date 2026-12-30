#!/usr/bin/env python3
import pandas as pd
import re
import os
from reframed import load_cbmodel

def extract_accession(gid):
    m = re.search(r'(GC[AF]_\d+\.\d+)', gid)
    return m.group(1) if m else gid

print("="*70)
print("FINALIZING ANALYSIS & GENERATING iTOL FILES")
print("="*70)

# 1. Extract Reaction Names using reframed
print("\n1. Extracting reaction names from model...")
model_file = "results/metabolic_models/GCA_000189435.3_ASM18943v3_genomic.xml"
model = load_cbmodel(model_file)

# Create a dictionary: ID -> Name
# FIX: model.reactions is a dict, so we iterate over .items()
rxn_names = {}
for rxn_id, rxn in model.reactions.items():
    name = rxn.name if rxn.name else rxn_id
    rxn_names[rxn_id] = name

print(f"   Found {len(rxn_names)} reactions in model.")

# 2. Load and Map Results
print("\n2. Mapping names to results...")
df = pd.read_csv('results/metabolic_reactions_phylo_signal_FINAL.tsv', sep='\t')

mapped_count = 0
final_names = []
for rxn_id in df['reaction']:
    # Try exact match first
    name = rxn_names.get(rxn_id)
    
    # If that fails, try stripping 'meta_R_' 
    if not name:
        clean_id = rxn_id.replace('meta_R_', '')
        name = rxn_names.get(clean_id)
        
    # Fallback: just use the clean BiGG ID
    if not name:
        name = rxn_id.replace('meta_R_', '')
        
    final_names.append(name)
    if name != rxn_id:
        mapped_count += 1

df['reaction_name'] = final_names
df.to_csv('results/metabolic_reactions_phylo_signal_NAMED.tsv', sep='\t', index=False)
print(f"   Mapped {mapped_count} reactions to descriptive names.")

# 3. Generate iTOL Files
print("\n3. Generating iTOL files...")
rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
rxn_df.index = [extract_accession(x) for x in rxn_df.index]
rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]

# Select top 5 Clonal and top 5 HGT
clonal = df[df['signal_type'] == 'Clonal'].sort_values('D').head(5)
hgt = df[df['signal_type'] == 'HGT-associated'].sort_values('D', ascending=False).head(5)
top_reactions = pd.concat([clonal, hgt])

created_files = []
for idx, row in top_reactions.iterrows():
    rxn_id = row['reaction']
    rxn_name = row['reaction_name']
    signal = row['signal_type']
    color = '#2166AC' if signal == 'Clonal' else '#B2182B'
    
    if rxn_id not in rxn_df.columns:
        continue
    
    # Create safe filename
    safe_name = rxn_id.replace('meta_R_', '').replace('/', '_')
    itol_file = f'results/itol_final_{safe_name}.txt'
    
    with open(itol_file, 'w') as f:
        f.write("DATASET_COLORSTRIP\n")
        f.write("SEPARATOR TAB\n")
        f.write(f"DATASET_LABEL\t{rxn_name}\n")
        f.write(f"COLOR\t{color}\n")
        f.write("SHOW_INTERNAL\t0\n")
        f.write("WIDTH\t100\n")
        f.write("\nDATA\n")
        
        for genome_id, present in rxn_df[rxn_id].items():
            if present == 1:
                f.write(f"{genome_id}\t{color}\t+\n")
    
    created_files.append(itol_file)
    print(f"   Created: {itol_file} ({rxn_name})")

# 4. Create Instructions
with open('results/itol_final_instructions.txt', 'w') as f:
    f.write("FINAL iTOL Upload Instructions\n")
    f.write("="*50 + "\n\n")
    f.write("1. Upload tree: results/veryfasttree_core414.nwk\n\n")
    f.write("2. Upload these dataset files:\n")
    for file in created_files:
        f.write(f"   - {file}\n")
    f.write("\n3. Legend:\n")
    f.write("   Blue strips = Clonal metabolic reactions (Lineage markers)\n")
    f.write("   Red strips = HGT-associated metabolic reactions (Mobile elements)\n")

print("\n✓ All done! Check results/itol_final_instructions.txt")
