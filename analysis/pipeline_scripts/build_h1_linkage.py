#!/usr/bin/env python3
"""Rebuild H1 resistance-marker linkage from AMRFinder coordinates.

The earlier H1 486-genome list and the 50-kb figure had no saved script or
per-marker distance table.  This version defines linkage transparently:
a marker is linked when a copy lies on the same contig and the minimum
distance between its interval and the PBP2a-encoding mecA interval is
<= 50,000 bp.  This is a proximity proxy, not proof of physical linkage
(contig breaks can hide genes and assembly errors can create false links).

Inputs: results/amrfinder/<genome>.tsv (coordinates), the 3,699 cohort,
        results/checkm2/passing_genomes.txt.
Outputs: results/h1_linkage_50kb_from_amrfinder.tsv
         results/h1_linkage_50kb_genomes.tsv
         results/h1_linkage_50kb_counts.tsv
         results/h1_linkage_50kb_comparison_vs_old.txt
"""
import csv
import glob
import os
from collections import defaultdict

BASE = "/home/benson/Documents/s_aureus_large_scale"


def bare(x):
    return "_".join(str(x).strip().split("_")[:2])


cohort = {
    bare(line.strip())
    for line in open(os.path.join(BASE, "results/checkm2/passing_genomes.txt"))
    if line.strip()
}

markers = {
    "Tn554_ant9": ["ant(9)-Ia"],
    "Tn554_ermA": ["erm(A)"],
    "pUB110_aadD1": ["aadD1"],
    "Tn4001_aacA": ["aac(6')-Ie/aph(2'')-Ia"],
    "pT181_tetL": ["tet(L)"],
}
gene2marker = {g: m for m, genes in markers.items() for g in genes}

# one AMRFinder file per retained genome
files = {}
for fp in glob.glob(os.path.join(BASE, "results/amrfinder/*.tsv")):
    acc = os.path.basename(fp)[:-4]
    b = bare(acc)
    if b in cohort:
        files.setdefault(b, []).append(fp)

mecA = defaultdict(list)
marker_hits = defaultdict(lambda: defaultdict(list))

for genome, fps in files.items():
    for fp in fps:
        with open(fp, newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                sym = row.get("Element symbol", "")
                rec = (row.get("Contig id", ""), int(row["Start"]), int(row["Stop"]))
                if sym == "mecA":
                    mecA[genome].append(rec)
                if sym in gene2marker:
                    marker_hits[genome][gene2marker[sym]].append((sym, *rec))


def min_distance(mec_list, hit_list):
    best = None
    best_pair = None
    for c1, s1, e1 in mec_list:
        for sym, c2, s2, e2 in hit_list:
            if c1 != c2:
                continue
            d = min(abs(s1 - e2), abs(s2 - e1))
            if best is None or d < best:
                best = d
                best_pair = (c1, s1, e1, c2, s2, e2, sym)
    return best, best_pair


rows = []
genome_linked = {}

for genome in sorted(mecA):
    mecs = mecA[genome]
    linked_markers = []
    for marker, genes in markers.items():
        hits = marker_hits[genome].get(marker, [])
        if not hits:
            rows.append({
                "genome": genome, "marker": marker, "n_mecA_copies": len(mecs),
                "n_marker_copies": 0, "mecA_contig": "", "mecA_start": "",
                "mecA_end": "", "marker_contig": "", "marker_start": "",
                "marker_end": "", "nearest_marker_gene": "", "min_distance_bp": "",
                "within_50kb": 0,
            })
            continue
        d, pair = min_distance(mecs, hits)
        linked = int(d is not None and d <= 50000)
        if linked:
            linked_markers.append(marker)
        rows.append({
            "genome": genome, "marker": marker, "n_mecA_copies": len(mecs),
            "n_marker_copies": len(hits),
            "mecA_contig": pair[0] if pair else "",
            "mecA_start": pair[1] if pair else "",
            "mecA_end": pair[2] if pair else "",
            "marker_contig": pair[3] if pair else "",
            "marker_start": pair[4] if pair else "",
            "marker_end": pair[5] if pair else "",
            "nearest_marker_gene": pair[6] if pair else "",
            "min_distance_bp": d if d is not None else "",
            "within_50kb": linked,
        })
    genome_linked[genome] = linked_markers

out = os.path.join(BASE, "results")
with open(os.path.join(out, "h1_linkage_50kb_from_amrfinder.tsv"), "w", newline="") as f:
    fields = list(rows[0].keys())
    w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
    w.writeheader()
    w.writerows(rows)

with open(os.path.join(out, "h1_linkage_50kb_genomes.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["genome", "n_markers_linked", "markers_linked", "any_linked"])
    for genome in sorted(mecA):
        lm = genome_linked[genome]
        w.writerow([genome, len(lm), ";".join(lm), int(bool(lm))])

with open(os.path.join(out, "h1_linkage_50kb_counts.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["marker", "n_genomes_linked", "n_mecA_genomes", "percent_mecA"])
    for marker in markers:
        n = sum(1 for g in mecA if marker in genome_linked[g])
        w.writerow([marker, n, len(mecA), round(100 * n / len(mecA), 2)])

linked_genomes = {g for g in mecA if genome_linked[g]}
old = {
    line.strip()
    for line in open(os.path.join(out, "h1_linked_resistance.txt"))
    if line.strip()
}
with open(os.path.join(out, "h1_linkage_50kb_comparison_vs_old.txt"), "w") as f:
    f.write("H1 50-kb linkage v2 (AMRFinder coordinates) vs old 486-genome list\n")
    f.write("====================================================================\n")
    f.write(f"old list: {len(old)} genomes\n")
    f.write(f"new linked set: {len(linked_genomes)} genomes from {len(mecA)} mecA+ genomes\n")
    f.write(f"overlap: {len(old & linked_genomes)}\n")
    f.write(f"old only: {len(old - linked_genomes)}\n")
    f.write(f"new only: {len(linked_genomes - old)}\n")
    f.write(f"old list outside cohort: {len(old - cohort)}\n")
    f.write("\nCaveat: proximity on the same contig is not proof of physical linkage;\n")
    f.write("contig breaks and assembly errors can affect distances.\n")

print("mecA+ genomes:", len(mecA))
print("linked genomes (any marker <=50 kb):", len(linked_genomes))
print("old list:", len(old), "overlap:", len(old & linked_genomes))
print("wrote H1 linkage tables")
