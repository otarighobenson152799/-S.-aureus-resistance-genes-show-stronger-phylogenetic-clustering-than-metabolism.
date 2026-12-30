import os

# Define the genomes and their flat_fna filenames
genomes = {
    'GCF_039622745.1': 'GCF_039622745.1_ASM3962274v1_genomic.fna',
    'GCF_039622675.1': 'GCF_039622675.1_ASM3962267v1_genomic.fna',
    'GCF_965641745.1': 'GCF_965641745.1_GPT24-03_genomic.fna',
    'GCF_984572965.1': 'GCF_984572965.1_GPT25-06_genomic.fna'
}

seqs = {}
# Extract the 10kb window (coordinates 40,000 to 50,000) from each genome
for name, fname in genomes.items():
    path = f"./genomes/flat_fna/{fname}"
    seq = ""
    with open(path) as f:
        for line in f:
            if not line.startswith(">"):
                seq += line.strip()
    # 0-based indexing: 39999 to 49999
    seqs[name] = seq[39999:49999]

# Calculate pairwise identity
names = list(seqs.keys())
print("Pairwise Nucleotide Identity of the 10kb SCCmec-XI Junction Region (40k-50k):")
print("-" * 70)
for i in range(len(names)):
    for j in range(i+1, len(names)):
        s1, s2 = seqs[names[i]], seqs[names[j]]
        matches = sum(1 for a, b in zip(s1, s2) if a == b)
        ident = matches / len(s1) * 100
        print(f"{names[i]} vs {names[j]}: {ident:.4f}%")
