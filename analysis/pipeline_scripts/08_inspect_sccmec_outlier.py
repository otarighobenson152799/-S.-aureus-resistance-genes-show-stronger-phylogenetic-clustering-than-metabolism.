from pathlib import Path
import pandas as pd

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"

accession = "GCF_026625485.1"
passing = (ROOT / "results/checkm2/passing_genomes.txt").read_text().splitlines()

genome = next(
    (x.strip() for x in passing if x.startswith(accession + "_")),
    None
)

if genome is None:
    raise ValueError("Genome not found in passing collection")

print("=" * 65)
print("SCCmec IV OUTLIER INSPECTION")
print("=" * 65)
print("Genome:", genome)

# AMRFinder output
amr_file = ROOT / "results/amrfinder" / f"{genome}.tsv"
amr = pd.read_csv(amr_file, sep="\t", low_memory=False)

print("\nAMRFinder beta-lactam and mec-related records:")
mask = (
    amr["Class"].astype(str).str.contains("BETA-LACTAM", case=False)
    | amr["Element symbol"].astype(str).str.contains(
        r"mec|bla", case=False, regex=True
    )
)

print(amr.loc[mask, [
    "Element symbol", "Element name", "Class",
    "Subclass", "Method", "% Coverage of reference",
    "% Identity to reference"
]].to_string(index=False))

# Bakta annotation
bakta_dir = ROOT / "genomes/all_3807/annotations" / accession
tsv_files = list(bakta_dir.glob("*.tsv"))

print("\nBakta annotation directory:", bakta_dir)
print("TSV files:", len(tsv_files))

for file in tsv_files:
    print("\nFile:", file.name)
    try:
        df = pd.read_csv(file, sep="\t", comment="#", low_memory=False)
        if df.empty:
            continue

        cols = [
            c for c in df.columns
            if c in ["locus_tag", "gene", "product", "sequence"]
        ]

        if cols:
            text = df[cols].fillna("").astype(str).agg(" ".join, axis=1)
            hits = df[
                text.str.contains(
                    r"mec|penicillin.binding|PBP2a|beta.lactam",
                    case=False,
                    regex=True
                )
            ]
            if not hits.empty:
                print(hits[cols].to_string(index=False))
    except Exception as e:
        print("Could not inspect:", e)

print("\nInspection complete.")
