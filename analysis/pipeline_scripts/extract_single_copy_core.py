import csv
from pathlib import Path
from collections import defaultdict

BASE = Path("results")
PAN = BASE / "panaroo_strict_4threads"
CORE = BASE / "core_genome"
OUT = CORE / "proteins"
QC = CORE / "qc"

OUT.mkdir(parents=True, exist_ok=True)
QC.mkdir(parents=True, exist_ok=True)

# Load the 140 selected cluster IDs
clusters = set((CORE / "single_copy_core_140.txt").read_text().split())
sequences = defaultdict(dict)

# Read presence/absence matrix: cluster -> genome -> locus tag
matrix = PAN / "gene_presence_absence.csv"
with matrix.open(newline="") as f:
    reader = csv.reader(f)
    header = next(reader)
    genomes = header[3:]

    for row in reader:
        if row[0] not in clusters:
            continue
        for genome, locus in zip(genomes, row[3:]):
            if locus:
                sequences[row[0]][(genome, locus)] = None

print("Selected clusters:", len(clusters))
print("Expected genomes:", len(genomes))

# Stream gene_data.csv and retrieve matching proteins
wanted = {
    (genome, locus, cluster)
    for cluster, records in sequences.items()
    for genome, locus in records
}

matched = set()
data = PAN / "gene_data.csv"

with data.open(newline="") as f:
    reader = csv.DictReader(f)
    for row in reader:
        genome = row["gff_file"]
        locus = row["annotation_id"]
        key_matches = [
            (genome, locus, cluster)
            for cluster in clusters
            if (genome, locus, cluster) in wanted
        ]
        for key in key_matches:
            cluster = key[2]
            protein = row["prot_sequence"].strip()
            sequences[cluster][(genome, locus)] = protein
            matched.add(key)

# Write FASTA and QC summary
qc_file = QC / "core_gene_quality.tsv"
with qc_file.open("w") as q:
    q.write("cluster\tsequences\tmin_aa\tmedian_aa\tmax_aa\tambiguous\tinternal_stops\n")

    for cluster in sorted(clusters):
        records = sequences[cluster]
        valid = [(k, v) for k, v in records.items() if v]
        lengths = sorted(len(v) for k, v in valid)
        ambiguous = sum(any(c not in "ACDEFGHIKLMNPQRSTVWY*" for c in v) for k, v in valid)
        stops = sum("*" in v[:-1] for k, v in valid)

        with (OUT / f"{cluster}.faa").open("w") as out:
            for (genome, locus), protein in sorted(valid):
                out.write(f">{genome}|{locus}\n{protein}\n")

        median = lengths[len(lengths)//2] if lengths else 0
        q.write(f"{cluster}\t{len(valid)}\t{min(lengths) if lengths else 0}\t{median}\t{max(lengths) if lengths else 0}\t{ambiguous}\t{stops}\n")

print("Matched records:", len(matched))
print("Expected records:", len(wanted))
print("Missing records:", len(wanted) - len(matched))
print("FASTA files:", len(list(OUT.glob("*.faa"))))
print("QC report:", qc_file)
