from pathlib import Path
from Bio import SeqIO
import pandas as pd

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"
genome = "GCF_026625485.1_ASM2662548v1_genomic"
directory = ROOT / "genomes/all_3807/annotations/GCF_026625485.1"

fna = directory / f"{genome}.fna"
gff = directory / f"{genome}.gff3"

records = list(SeqIO.parse(fna, "fasta"))

print("ASSEMBLY CONTIGS")
for r in records:
    print(r.id, len(r.seq), r.description)

print("\nGFF3 CONTIGS")
gff_contigs = set()
with open(gff) as handle:
    for line in handle:
        if not line.startswith("#"):
            gff_contigs.add(line.split("\t")[0])

print(sorted(gff_contigs))

# AMRFinder partial mecR1 coordinates
start, end = 1087572, 1088489

print("\nCHECKING EACH CONTIG FOR THE AMRFINDER COORDINATE RANGE")
for r in records:
    if len(r.seq) >= end:
        print(f"\nCandidate contig: {r.id}")
        print("Length:", len(r.seq))
        print("Sequence around reported coordinates:")
        left = max(0, start - 5001)
        right = min(len(r.seq), end + 5000)
        print(str(r.seq[left:right])[:200] + " ...")

# Show GFF3 CDS features in the corresponding coordinate neighborhood
features = []
with open(gff) as handle:
    for line in handle:
        if line.startswith("#"):
            continue
        x = line.rstrip().split("\t")
        if len(x) != 9 or x[2] != "CDS":
            continue
        features.append({
            "contig": x[0],
            "start": int(x[3]),
            "end": int(x[4]),
            "strand": x[6],
            "attributes": x[8]
        })

df = pd.DataFrame(features)

print("\nFEATURES AROUND 1,087,572–1,088,489:")
for contig in df["contig"].unique():
    nearby = df[
        (df.contig == contig) &
        (df.start <= end + 5000) &
        (df.end >= start - 5000)
    ].sort_values("start")

    if not nearby.empty:
        print("\nContig:", contig)
        print(nearby.to_string(index=False))

