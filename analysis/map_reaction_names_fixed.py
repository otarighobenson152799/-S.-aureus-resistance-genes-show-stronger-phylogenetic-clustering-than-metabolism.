import xml.etree.ElementTree as ET
import pandas as pd

# Parse one model to get names
model_file = "results/metabolic_models/GCA_000189435.3_ASM18943v3_genomic.xml"
tree = ET.parse(model_file)
root = tree.getroot()

reaction_names = {}

# 1. Try without namespace (common in some CarveMe outputs)
for r in root.iter('reaction'):
    rid = r.get('id')
    name = r.get('name')
    if rid and name:
        reaction_names[rid] = name

# 2. If we got nothing, try with common SBML namespaces
if not reaction_names:
    ns_list = [
        '{http://www.sbml.org/sbml/level3/version1/core}',
        '{http://www.sbml.org/sbml/level2/version4/core}'
    ]
    for ns in ns_list:
        for r in root.iter(f'{ns}reaction'):
            rid = r.get('id')
            name = r.get('name')
            if rid and name:
                reaction_names[rid] = name
        if reaction_names:
            break

print(f"Found {len(reaction_names)} reaction names in XML.")

# Load results
df = pd.read_csv('results/metabolic_reactions_phylo_signal_FINAL.tsv', sep='\t')

print("\nMAPPING REACTION NAMES")
print("="*70)
mapped_count = 0
for idx, row in df.iterrows():
    rxn_id = row['reaction']
    # CarveMe often uses the BiGG ID directly. Strip 'meta_R_' to check.
    bigg_id = rxn_id.replace('meta_R_', '')
    
    # Check both the full ID and the stripped ID
    name = reaction_names.get(rxn_id) or reaction_names.get(bigg_id)
    
    if not name:
        name = "Unknown (BiGG: " + bigg_id + ")"
    else:
        mapped_count += 1
        
    print(f"{rxn_id:25} -> {name}")
    df.at[idx, 'reaction_name'] = name

print(f"\nMapped {mapped_count}/{len(df)} reactions.")
df.to_csv('results/metabolic_reactions_phylo_signal_NAMED.tsv', sep='\t', index=False)
