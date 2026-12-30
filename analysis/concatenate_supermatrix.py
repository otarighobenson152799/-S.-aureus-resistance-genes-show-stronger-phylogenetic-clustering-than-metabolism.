import os
from collections import defaultdict

print("🔄 Starting supermatrix concatenation...")

align_dir = "results/core_gene_alignments"
out_dir = "results/phylogeny"
os.makedirs(out_dir, exist_ok=True)

fasta_files = sorted([f for f in os.listdir(align_dir) if f.endswith('.aligned.fasta')])
print(f"📊 Found {len(fasta_files)} aligned genes to concatenate.")

all_genomes = set()
for fasta in fasta_files:
    filepath = os.path.join(align_dir, fasta)
    with open(filepath, 'r') as f:
        for line in f:
            if line.startswith('>'):
                full_header = line[1:].strip()
                genome_id = full_header.split('|')[0]
                all_genomes.add(genome_id)

print(f"🔢 Total unique genomes: {len(all_genomes)}")

genome_seqs = {g: [] for g in all_genomes}
partition_info = []
current_pos = 0

for fasta in fasta_files:
    gene_name = fasta.replace('.aligned.fasta', '')
    filepath = os.path.join(align_dir, fasta)
    
    gene_genomes = {}
    gene_length = 0
    
    with open(filepath, 'r') as f:
        current_genome = None
        current_seq = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if current_genome:
                    gene_genomes[current_genome] = "".join(current_seq)
                    gene_length = len(gene_genomes[current_genome])
                full_header = line[1:].strip()
                current_genome = full_header.split('|')[0]
                current_seq = []
            else:
                current_seq.append(line)
        if current_genome:
            gene_genomes[current_genome] = "".join(current_seq)
            gene_length = len(gene_genomes[current_genome])
    
    for g in all_genomes:
        if g in gene_genomes:
            genome_seqs[g].append(gene_genomes[g])
        else:
            genome_seqs[g].append('-' * gene_length)
    
    partition_info.append(f"DNA, {gene_name} = {current_pos + 1}-{current_pos + gene_length}")
    current_pos += gene_length

print(f"✍️  Writing supermatrix.fasta ({len(genome_seqs)} genomes, {current_pos} total sites)...")
supermatrix_path = os.path.join(out_dir, "supermatrix.fasta")
with open(supermatrix_path, 'w') as out_f:
    for g, seqs in genome_seqs.items():
        out_f.write(f">{g}\n")
        full_seq = "".join(seqs)
        for i in range(0, len(full_seq), 80):
            out_f.write(full_seq[i:i+80] + "\n")

print(f"✍️  Writing partition.txt...")
partition_path = os.path.join(out_dir, "partition.txt")
with open(partition_path, 'w') as part_f:
    part_f.write("\n".join(partition_info) + "\n")

print("==========================================")
print("✅ Supermatrix concatenation COMPLETE!")
print(f"📁 Supermatrix: {supermatrix_path}")
print(f"📁 Partitions:  {partition_path}")
print(f"🔢 Genomes: {len(genome_seqs)}")
print(f"🔢 Total sites: {current_pos}")
print("==========================================")
