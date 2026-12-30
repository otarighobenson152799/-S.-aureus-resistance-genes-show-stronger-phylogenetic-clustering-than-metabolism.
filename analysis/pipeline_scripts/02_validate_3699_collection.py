#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"

# =====================================================
# 1. LOAD THE 3,699 RETAINED GENOME ACCESSIONS
# =====================================================

passing_file = ROOT / "results/checkm2/passing_genomes.txt"

if not passing_file.exists():
    raise FileNotFoundError(f"Missing file: {passing_file}")

passing = {
    line.strip()
    for line in passing_file.read_text().splitlines()
    if line.strip()
}

print("=" * 70)
print("3,699-GENOME ACCESSION VALIDATION")
print("=" * 70)

print(f"\nPassing genome accessions: {len(passing)}")

# =====================================================
# 2. EXTRACT PANAROO ACCESSIONS
# =====================================================

# Use the final strict pangenome, not the older merged attempt.
panaroo_file = ROOT / "results/panaroo_strict_4threads/gene_presence_absence.csv"

if not panaroo_file.exists():
    raise FileNotFoundError(f"Missing file: {panaroo_file}")

panaroo_columns = pd.read_csv(
    panaroo_file,
    nrows=0
).columns.tolist()

bare = lambda x: "_".join(str(x).strip().split("_")[:2])

panaroo_genomes = {bare(x) for x in panaroo_columns[3:]}

# =====================================================
# 3. EXTRACT CHECKM2 ACCESSIONS
# =====================================================

quality_file = ROOT / "results/checkm2/quality_report.tsv"

quality = pd.read_csv(
    quality_file,
    sep="\t",
    usecols=["Name"]
)

checkm_genomes = {bare(x) for x in quality["Name"].dropna().astype(str)}

# The final cohort file contains full genome names; metadata uses short
# accessions. Compare everything on the short accession (e.g. GCA_000189435.3).
passing_short = {bare(x) for x in passing}

# =====================================================
# 4. COMPARE DATASETS
# =====================================================

def compare(name, genome_set):

    overlap = passing_short & genome_set
    missing = passing_short - genome_set
    extra = genome_set - passing_short

    print(f"\n{'-' * 60}")
    print(name)
    print(f"{'-' * 60}")

    print(f"Total accessions:       {len(genome_set)}")
    print(f"Overlap with 3,699:     {len(overlap)}")
    print(f"Missing accessions:     {len(missing)}")
    print(f"Extra accessions:       {len(extra)}")

    if missing:
        print("\nExamples missing:")
        for accession in sorted(missing)[:5]:
            print(" ", accession)

    if extra:
        print("\nExamples extra:")
        for accession in sorted(extra)[:5]:
            print(" ", accession)

    return {
        "dataset": name,
        "total_accessions": len(genome_set),
        "overlap": len(overlap),
        "missing": len(missing),
        "extra": len(extra),
        "exact_match": passing_short == genome_set
    }

# =====================================================
# 5. VALIDATE METADATA
# =====================================================

metadata_file = ROOT / "metadata/all_genomes.tsv"

if not metadata_file.exists():
    raise FileNotFoundError(f"Missing file: {metadata_file}")

metadata = pd.read_csv(
    metadata_file,
    sep="\t",
    low_memory=False
)

print("\nMETADATA SUMMARY")
print(f"Rows: {len(metadata)}")
print(f"Unique accessions: {metadata['accession'].nunique()}")
print(f"Duplicate accession rows: {metadata['accession'].duplicated().sum()}")

metadata_genomes = {bare(x) for x in metadata["accession"].dropna().astype(str)}

# =====================================================
# 6. RUN COMPARISONS
# =====================================================

results = []

results.append(compare("PANAROO", panaroo_genomes))
results.append(compare("CHECKM2 QUALITY REPORT", checkm_genomes))
results.append(compare("METADATA", metadata_genomes))

# =====================================================
# 7. SAVE VALIDATION REPORT
# =====================================================

report_dir = ROOT / "figures" / "source_data"
report_dir.mkdir(parents=True, exist_ok=True)

report = pd.DataFrame(results)

report_file = report_dir / "3699_genome_validation_summary.csv"

report.to_csv(report_file, index=False)

# Save accession differences for further investigation
for name, genome_set in [
    ("panaroo", panaroo_genomes),
    ("checkm2", checkm_genomes),
    ("metadata", metadata_genomes)
]:

    missing = sorted(passing_short - genome_set)
    extra = sorted(genome_set - passing_short)

    pd.DataFrame({"accession": missing}).to_csv(
        report_dir / f"{name}_missing_accessions.csv",
        index=False
    )

    pd.DataFrame({"accession": extra}).to_csv(
        report_dir / f"{name}_extra_accessions.csv",
        index=False
    )

# =====================================================
# 8. FINAL SUMMARY
# =====================================================

print("\n" + "=" * 70)
print("FINAL VALIDATION SUMMARY")
print("=" * 70)

print(report.to_string(index=False))

print("\nValidation report saved:")
print(report_file)

print("\nIMPORTANT:")
print("An exact match requires 3,699 overlapping accessions,")
print("zero missing accessions, and zero extra accessions.")

print("\nValidation completed.")
print("=" * 70)
