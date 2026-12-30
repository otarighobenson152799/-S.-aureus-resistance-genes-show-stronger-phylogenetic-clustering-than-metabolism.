from pathlib import Path
from collections import Counter
import csv

base = Path("results/core_genome/proteins")
out = Path("results/core_genome/qc/core_sequence_outliers.tsv")

with out.open("w") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["cluster", "genome_locus", "length_aa", "issue"])

    for file in sorted(base.glob("*.faa")):
        records = {}
        header = None
        seq = ""

        def save():
            if header is not None:
                records[header] = seq

        for line in file.read_text().splitlines():
            if line.startswith(">"):
                save()
                header = line[1:]
                seq = ""
            else:
                seq += line.strip()
        save()

        lengths = [len(s) for s in records.values()]
        if not lengths:
            continue

        med = sorted(lengths)[len(lengths)//2]

        for name, protein in records.items():
            issues = []
            if len(protein) < 0.67 * med:
                issues.append("short")
            if len(protein) > 1.5 * med:
                issues.append("long")
            if any(c not in "ACDEFGHIKLMNPQRSTVWY*" for c in protein):
                issues.append("ambiguous")
            if "*" in protein[:-1]:
                issues.append("internal_stop")
            if issues:
                w.writerow([file.stem, name, len(protein), ";".join(issues)])

print("Report:", out)
