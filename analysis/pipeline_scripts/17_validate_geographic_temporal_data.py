from pathlib import Path
import pandas as pd

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"
source = ROOT / "figures/source_data/figure3_population_metadata_3699.csv"
out = ROOT / "figures/source_data"

df = pd.read_csv(source)

print("=" * 70)
print("FIGURE 4: GEOGRAPHIC AND TEMPORAL METADATA")
print("=" * 70)

for col in ["country", "year", "source", "host"]:
    if col not in df.columns:
        print(f"\n{col}: NOT FOUND")
        continue

    x = df[col].astype("string").str.strip()
    invalid = ["", "-", "NA", "N/A", "nan", "None",
               "unknown", "Unknown", "Not reported"]
    x = x.mask(x.isin(invalid))

    print(f"\n{col.upper()}")
    print("Assigned:", x.notna().sum())
    print("Missing:", x.isna().sum())
    print("Unique categories:", x.nunique())

    print("\nTop 20:")
    print(x.value_counts().head(20).to_string())

    if col == "year":
        numeric = pd.to_numeric(x, errors="coerce")
        print("\nYear range:", numeric.min(), "-", numeric.max())
        print("\nAnnual counts:")
        print(numeric.value_counts().sort_index().to_string())

        df["year_clean"] = numeric

    else:
        df[f"{col}_clean"] = x

# Export cleaned metadata for Figure 4
df.to_csv(
    out / "figure4_geographic_temporal_metadata.csv",
    index=False
)

print("\nCleaned metadata saved.")
