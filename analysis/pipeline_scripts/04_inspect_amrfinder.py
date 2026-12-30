from pathlib import Path
import pandas as pd

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"

AMR_DIR = ROOT / "results/amrfinder"
PASSING_FILE = ROOT / "results/checkm2/passing_genomes.txt"

passing = {
    x.strip()
    for x in PASSING_FILE.read_text().splitlines()
    if x.strip()
}

print("=" * 70)
print("AMRFINDER DATASET INSPECTION")
print("=" * 70)

# Identify AMRFinder files corresponding to retained genomes
files = {
    f.stem: f
    for f in AMR_DIR.glob("*.tsv")
}

matched = passing.intersection(files)
missing = passing - set(files)

print("\nGENOME COVERAGE")
print("Retained genomes:", len(passing))
print("AMRFinder files:", len(files))
print("Matched genomes:", len(matched))
print("Missing genomes:", len(missing))

if missing:
    print("\nExamples of missing genomes:")
    for x in sorted(missing)[:10]:
        print(x)

# Inspect one representative AMRFinder result
if matched:
    accession = sorted(matched)[0]
    file = files[accession]

    print("\nREPRESENTATIVE FILE")
    print(file.name)

    df = pd.read_csv(file, sep="\t", low_memory=False)

    print("\nColumns:")
    for col in df.columns:
        print("-", col)

    print("\nNumber of AMR records:", len(df))

    print("\nFirst five records:")
    print(df.head().to_string(index=False))

    print("\nMissing values by column:")
    print(df.isna().sum().to_string())

# Summarize file sizes
sizes = [f.stat().st_size for f in files.values()]

print("\nFILE SUMMARY")
print("Total size (MB):", round(sum(sizes) / 1e6, 2))
print("Empty files:", sum(size == 0 for size in sizes))

print("\nInspection complete.")
print("=" * 70)
