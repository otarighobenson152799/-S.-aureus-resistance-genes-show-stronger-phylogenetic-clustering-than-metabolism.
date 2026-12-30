import pandas as pd
from pathlib import Path

print("🔍 Diagnosing gff_file column...")
gene_data = pd.read_csv("results/panaroo_strict_4threads/gene_data.csv", delimiter=',')

# Show what columns exist
print(f"\n📋 Columns in gene_data.csv:")
for i, col in enumerate(gene_data.columns):
    print(f"   {i}: '{col}'")

# Find the gff_file column
gff_col = next((c for c in gene_data.columns if 'gff' in c.lower()), None)
if gff_col:
    print(f"\n✅ Found gff column: '{gff_col}'")
    print(f"\n📝 First 5 values in '{gff_col}':")
    for i, val in enumerate(gene_data[gff_col].head(5)):
        print(f"   {i+1}: {val}")
        print(f"       Path().stem = {Path(str(val)).stem}")
    
    # Extract genome IDs
    gene_data['genome_id'] = gene_data[gff_col].apply(lambda x: Path(str(x)).stem)
    unique_genomes = gene_data['genome_id'].nunique()
    print(f"\n🔢 Total unique genome IDs extracted: {unique_genomes}")
    print(f"\n📝 First 10 extracted genome IDs:")
    for gid in gene_data['genome_id'].unique()[:10]:
        print(f"   - {gid}")
else
    print(f"\n❌ Could not find gff column!")
    print(f"   Available columns: {list(gene_data.columns)}")
