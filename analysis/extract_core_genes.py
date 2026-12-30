#!/usr/bin/env python3
"""Extract DNA sequences for the 140 single-copy core clusters (Option D, fixed).

Root-cause correction
---------------------
The earlier version failed for two independent reasons:

1. It treated `gene_data.csv` column 0 (`gff_file`) as the gene/cluster ID.
   The actual cluster names live in `gene_presence_absence.csv` ("Gene"), and
   are linked to `gene_data.csv` through (genome, locus_tag).
2. It requested columns named `genome_id` and `sequence`.  `gene_data.csv`
   has neither: the genome ID is in `gff_file` and the nucleotide CDS is in
   `dna_sequence`.

A `Path(gff_file).stem` step is used only when `gff_file` is an actual file
path.  In this strict Panaroo run `gff_file` already contains bare genome IDs
such as `GCA_008934035.1_ASM893403v1_genomic`; calling `Path(...).stem` on
those is destructive because the final suffix is `.1_ASM893403v1_genomic`,
yielding only `GCA_008934035`.  The code records this and never stems a bare
genome ID.

Outputs: results/core_gene_fastas/<cluster>.fasta (one record per genome),
         results/core_gene_fastas/dna_extraction_qc.tsv,
         results/core_gene_fastas/option_d_parsing_report.txt
"""
import csv
import os
import statistics
import time
from collections import defaultdict
from pathlib import Path

BASE = Path(__file__).resolve().parent
PAN = BASE / "results" / "panaroo_strict_4threads"
CORE = BASE / "results" / "core_genome"
OUT = BASE / "results" / "core_gene_fastas"
OUT.mkdir(parents=True, exist_ok=True)

clusters = set((CORE / "single_copy_core_140.txt").read_text().split())
print(f"Clusters requested: {len(clusters)}", flush=True)

# ---- genome|locus -> cluster, from the final Panaroo matrix ----
locus_to_cluster = {}
per_cluster_loci = defaultdict(set)
matrix_genomes = set()
with (PAN / "gene_presence_absence.csv").open(newline="") as f:
    reader = csv.reader(f)
    header = next(reader)
    genomes = header[3:]
    matrix_genomes = set(genomes)
    for row in reader:
        cluster = row[0]
        if cluster not in clusters:
            continue
        for genome, locus in zip(genomes, row[3:]):
            locus = locus.strip()
            if not locus:
                continue
            key = f"{genome}|{locus}"
            if key in locus_to_cluster and locus_to_cluster[key] != cluster:
                raise SystemExit(f"Locus {key} assigned to two clusters")
            locus_to_cluster[key] = cluster
            per_cluster_loci[cluster].add(key)
print(f"Matrix genomes: {len(genomes)}; core loci mapped: {len(locus_to_cluster)}", flush=True)

# ---- stream gene_data.csv ----
handles = {c: (OUT / f"{c}.fasta").open("w") for c in sorted(clusters)}
found = set()
counts = defaultdict(int)
nt_lengths = defaultdict(list)
n_not_mult3 = defaultdict(int)
internal_stops = defaultdict(int)
protein_len_mismatch = defaultdict(int)

nrows = 0
n_pathlike = 0
n_stem_changed = 0
unknown_genomes = set()
start = time.time()

with (PAN / "gene_data.csv").open(newline="") as f:
    reader = csv.DictReader(f)
    for row in reader:
        nrows += 1
        if nrows % 1000000 == 0:
            print(f"  scanned {nrows} rows, matched {len(found)}, {time.time()-start:.0f}s", flush=True)

        gff = row["gff_file"]
        is_path = (os.sep in gff) or ("/" in gff)
        if is_path:
            n_pathlike += 1
            # Only strip a real annotation-file extension from a real path.
            genome = Path(gff).stem
            if genome != gff:
                n_stem_changed += 1
        else:
            # Bare genome IDs must be used verbatim: Path.stem would truncate
            # "GCA_008934035.1_ASM893403v1_genomic" to "GCA_008934035".
            genome = gff
        if genome not in matrix_genomes:
            unknown_genomes.add(gff)
            continue

        key = f"{genome}|{row['annotation_id']}"
        cluster = locus_to_cluster.get(key)
        if cluster is None:
            continue
        if key in found:
            print(f"WARNING duplicate gene_data row for {key}", flush=True)
            continue
        found.add(key)
        counts[cluster] += 1

        dna = row["dna_sequence"].strip().upper()
        prot = row["prot_sequence"].strip()
        nt_lengths[cluster].append(len(dna))
        if len(dna) % 3 != 0:
            n_not_mult3[cluster] += 1
        coding = dna[:-3] if dna[-3:] in ("TAA", "TAG", "TGA") else dna
        if any(coding[i:i + 3] in ("TAA", "TAG", "TGA")
               for i in range(0, len(coding) - 2, 3)):
            internal_stops[cluster] += 1
        if len(dna) not in (3 * len(prot), 3 * (len(prot) + 1)):
            protein_len_mismatch[cluster] += 1
        handles[cluster].write(f">{key}\n{dna}\n")

for h in handles.values():
    h.close()

# ---- QC ----
with (OUT / "dna_extraction_qc.tsv").open("w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["cluster", "n_matrix_loci", "n_dna_sequences", "min_nt", "median_nt",
                "max_nt", "n_not_multiple_of_3", "n_internal_stop",
                "n_length_protein_mismatch"])
    for c in sorted(clusters):
        lens = nt_lengths.get(c, [])
        w.writerow([c, len(per_cluster_loci[c]), counts.get(c, 0),
                    min(lens) if lens else 0,
                    int(statistics.median(lens)) if lens else 0,
                    max(lens) if lens else 0,
                    n_not_mult3.get(c, 0), internal_stops.get(c, 0),
                    protein_len_mismatch.get(c, 0)])

missing = sorted(set(locus_to_cluster) - found)
with (OUT / "missing_dna_loci.tsv").open("w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["genome_locus", "cluster"])
    for key in missing:
        w.writerow([key, locus_to_cluster[key]])

with (OUT / "option_d_parsing_report.txt").open("w") as f:
    f.write("Option D parsing report\n")
    f.write("========================\n")
    f.write(f"gene_data rows scanned: {nrows}\n")
    f.write(f"gff_file values containing a path separator: {n_pathlike}\n")
    f.write(f"rows where a stem operation was applied: {n_stem_changed}\n")
    f.write(f"unique gff_file values not present in the matrix: {len(unknown_genomes)}\n")
    f.write(f"matrix genomes: {len(genomes)}\n")
    f.write(f"core loci mapped: {len(locus_to_cluster)}\n")
    f.write(f"core loci recovered: {len(found)}\n")
    f.write(f"core loci missing: {len(missing)}\n")
    f.write(f"FASTA files written: {len(list(OUT.glob('*.fasta')))}\n")
    f.write("\nInterpretation:\n")
    f.write("1. The old extraction returned 0 genes because it used column 0\n")
    f.write("   (gff_file) as the cluster ID and looked for a nonexistent\n")
    f.write("   'sequence' column. Cluster names must be joined through the\n")
    f.write("   presence/absence matrix (genome|locus_tag).\n")
    f.write("2. A blind Path(gff_file).stem fix is harmful in this run. Example:\n")
    f.write("   Path('GCA_008934035.1_ASM893403v1_genomic').stem ==\n")
    f.write("   'GCA_008934035', because the version dot is parsed as a file\n")
    f.write("   extension. Applying it to every row produced 0 matches in a\n")
    f.write("   test run. The correct rule is: use bare IDs verbatim; only strip\n")
    f.write("   .gff/.gff3 from genuine file paths.\n")

print(f"Scanned rows: {nrows}", flush=True)
print(f"gff_file path-like: {n_pathlike}; stem changed: {n_stem_changed}", flush=True)
print(f"Unknown gff_file values: {len(unknown_genomes)}", flush=True)
print(f"Unique loci found: {len(found)} / {len(locus_to_cluster)}", flush=True)
print(f"Missing loci: {len(missing)}", flush=True)
print(f"Elapsed: {time.time()-start:.0f}s", flush=True)
