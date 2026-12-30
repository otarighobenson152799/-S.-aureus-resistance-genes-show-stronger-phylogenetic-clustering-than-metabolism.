import csv, sys
from collections import defaultdict, Counter
from pathlib import Path

path = 'results/panaroo_strict_4threads/gene_data.csv'
print("opening", path, flush=True)

ann_to_genomes = defaultdict(list)
n_rows = 0

with open(path, newline='') as f:
    reader = csv.DictReader(f)
    print("columns:", reader.fieldnames, flush=True)
    for row in reader:
        n_rows += 1
        ann = (row.get('annotation_id') or '').strip()
        gff = (row.get('gff_file') or '').strip()
        if ann and gff:
            ann_to_genomes[ann].append(Path(gff).stem)

print("rows:", n_rows, flush=True)
print("annotations:", len(ann_to_genomes), flush=True)

genomes = {g for gs in ann_to_genomes.values() for g in gs}
print("unique genomes:", len(genomes), flush=True)
print("sample genome IDs:", list(genomes)[:5], flush=True)

single = [a for a, gs in ann_to_genomes.items()
          if all(c == 1 for c in Counter(gs).values()) and len(set(gs)) >= 3699*0.99]
print("single-copy core genes:", len(single), flush=True)

with open('results/single_copy_core_genes.txt', 'w') as out:
    out.write('\n'.join(single) + '\n')
print("wrote results/single_copy_core_genes.txt", flush=True)
