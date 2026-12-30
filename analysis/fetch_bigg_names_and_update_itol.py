import pandas as pd
import requests
import re
import os

def extract_accession(gid):
    m = re.search(r'(GC[AF]_\d+\.\d+)', gid)
    return m.group(1) if m else gid

print("="*70)
print("FETCHING BIOLOGICAL NAMES FROM BiGG DATABASE")
print("="*70)

# 1. Load results
df = pd.read_csv('results/metabolic_reactions_phylo_signal_FINAL.tsv', sep='\t')

# 2. Fetch names
print("\nFetching names from BiGG...")
real_names = []
for rxn_id in df['reaction']:
    bigg_id = rxn_id.replace('meta_R_', '')
    try:
        # Query BiGG API
        response = requests.get(f'http://bigg.ucsd.edu/api/v2/universal/reactions/{bigg_id}', timeout=5)
        if response.status_code == 200:
            data = response.json()
            name = data.get('name', bigg_id)
        else:
            name = bigg_id
    except Exception:
        name = bigg_id
    
    real_names.append(name)
    print(f"  {bigg_id:15} -> {name}")

df['reaction_name'] = real_names
df.to_csv('results/metabolic_reactions_phylo_signal_NAMED.tsv', sep='\t', index=False)

# 3. Regenerate iTOL files with real names
print("\nRegenerating iTOL files with descriptive names...")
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
    
    safe_name = rxn_id.replace('meta_R_', '').replace('/', '_')
    itol_file = f'results/itol_final_{safe_name}.txt'
    
    with open(itol_file, 'w') as f:
        f.write("DATASET_COLORSTRIP\n")
        f.write("SEPARATOR TAB\n")
        f.write(f"DATASET_LABEL\t{rxn_name}\n")  # Now uses the real name!
        f.write(f"COLOR\t{color}\n")
        f.write("SHOW_INTERNAL\t0\n")
        f.write("WIDTH\t100\n")
        f.write("\nDATA\n")
        
        for genome_id, present in rxn_df[rxn_id].items():
            if present == 1:
                f.write(f"{genome_id}\t{color}\t+\n")
    
    created_files.append(itol_file)
    print(f"   Updated: {itol_file} ({rxn_name})")

# 4. Update Instructions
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

print("\n✓ All done! Names are now biologically descriptive.")
