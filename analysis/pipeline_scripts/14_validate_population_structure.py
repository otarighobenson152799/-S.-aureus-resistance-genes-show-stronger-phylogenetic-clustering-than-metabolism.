from pathlib import Path
import pandas as pd

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"

metadata_file = ROOT / "metadata/all_genomes.tsv"
passing_file = ROOT / "results/checkm2/passing_genomes.txt"

print("=" * 70)
print("FIGURE 3: POPULATION STRUCTURE VALIDATION")
print("=" * 70)

# Load final 3,699-genome collection
passing = [
    x.strip()
    for x in passing_file.read_text().splitlines()
    if x.strip()
]

passing_df = pd.DataFrame({"genome": passing})
passing_df["accession"] = passing_df["genome"].str.extract(
    r"^(GC[AF]_\d+\.\d+)"
)

# Load metadata
metadata = pd.read_csv(
    metadata_file,
    sep="\t",
    low_memory=False
)

print("\nMetadata dimensions:", metadata.shape)
print("Metadata columns:", metadata.columns.tolist())

# Normalize accession identifiers
metadata["accession"] = metadata["accession"].astype(str).str.strip()

# Match the final collection
matched = passing_df.merge(
    metadata,
    on="accession",
    how="left",
    suffixes=("", "_metadata")
)

if len(matched) != 3699:
    raise ValueError("Unexpected number of rows after metadata matching.")

print("\nFINAL COLLECTION")
print("Genomes:", len(passing_df))
print("Matched metadata rows:", matched["mlst_st"].notna().sum()
      if "mlst_st" in matched.columns else "MLST column unavailable")

# Typing coverage
for col in ["mlst_st", "mlst_cc", "spa_type"]:
    if col not in matched.columns:
        print(f"\n{col}: COLUMN NOT FOUND")
        continue

    valid = (
        matched[col].notna() &
        ~matched[col].astype(str).str.strip().isin(
            ["", "NA", "nan", "None", "unknown", "Unknown"]
        )
    )

    print(f"\n{col}")
    print("Assigned:", int(valid.sum()))
    print("Missing:", int((~valid).sum()))
    print("Coverage:", f"{valid.mean() * 100:.2f}%")
    print("Unique types:", matched.loc[valid, col].nunique())

    print("\nTop 20:")
    print(
        matched.loc[valid, col]
        .astype(str)
        .value_counts()
        .head(20)
        .to_string()
    )

# Save matched metadata
output = ROOT / "figures/source_data/figure3_population_metadata_3699.csv"
output.parent.mkdir(parents=True, exist_ok=True)
matched.to_csv(output, index=False)

print("\nSaved matched metadata:")
print(output)

