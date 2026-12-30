#!/usr/bin/env python3
import re
import xml.etree.ElementTree as ET

# Use the test model we validated earlier
model_file = "results/metabolic_models/GCA_000189435.3_ASM18943v3_genomic.xml"
tree = ET.parse(model_file)
root = tree.getroot()

# Define namespaces (SBML usually uses these)
ns = {'sbml': 'http://www.sbml.org/sbml/level3/version1/core'}

# Dictionary to store ID -> Name
reaction_names = {}

# Parse reactions
for reaction in root.iter('{http://www.sbml.org/sbml/level3/version1/core}reaction'):
    rxn_id = reaction.get('id')
    # Look for name attribute or annotation
    name = reaction.get('name', '')
    if not name:
        # Try to find name in annotation
        for annotation in reaction.iter('{http://www.sbml.org/sbml/level3/version1/core}annotation'):
            # Simplified search for common name patterns
            text = ET.tostring(annotation, encoding='unicode')
            match = re.search(r'dc:description="([^"]+)"', text)
            if match:
                name = match.group(1)
                break
    
    if rxn_id and name:
        reaction_names[rxn_id] = name

# Load our results and map names
import pandas as pd
df = pd.read_csv('results/metabolic_reactions_phylo_signal_FINAL.tsv', sep='\t')

print("MAPPING REACTION NAMES")
print("="*70)
for _, row in df.iterrows():
    rxn_id = row['reaction']
    name = reaction_names.get(rxn_id, "Unknown")
    print(f"{rxn_id:25} -> {name}")

# Save mapped results
df['reaction_name'] = df['reaction'].map(reaction_names).fillna('Unknown')
df.to_csv('results/metabolic_reactions_phylo_signal_NAMED.tsv', sep='\t', index=False)
print("\n✓ Saved mapped results to results/metabolic_reactions_phylo_signal_NAMED.tsv")
