from pathlib import Path
import pandas as pd

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"
source = ROOT / "figures/source_data/figure3_population_metadata_3699.csv"
out = ROOT / "figures/source_data"
out.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(source, dtype={"mlst_st": str})

if len(df) != 3699 or df["accession"].nunique() != 3699:
    raise ValueError("Expected exactly 3,699 unique genomes.")

columns = ["mlst_st", "mlst_cc", "spa_type"]

def clean_value(series):
    x = series.astype("string").str.strip()
    invalid = ["", "-", "NA", "N/A", "nan", "None",
               "unknown", "Unknown", "Not assigned"]
    return x.mask(x.isin(invalid))

summary = []

for col in columns:
    cleaned = clean_value(df[col])
    valid = cleaned.dropna()

    counts = (
        valid.value_counts()
        .rename_axis("type")
        .reset_index(name="genomes")
    )
    counts["percent_all_genomes"] = counts["genomes"] / 3699 * 100
    counts["percent_typed_genomes"] = counts["genomes"] / len(valid) * 100

    counts.to_csv(out / f"figure3_{col}_clean_counts.csv", index=False)

    summary.append({
        "typing_method": col,
        "total_genomes": 3699,
        "assigned": len(valid),
        "unassigned": 3699 - len(valid),
        "coverage_percent": len(valid) / 3699 * 100,
        "unique_types": valid.nunique()
    })

    print(f"\n{col}:")
    print("Assigned:", len(valid))
    print("Unassigned:", 3699 - len(valid))
    print("Unique types:", valid.nunique())
    print("\nTop 20:")
    print(counts.head(20).to_string(
        index=False,
        formatters={
            "percent_all_genomes": "{:.2f}%".format,
            "percent_typed_genomes": "{:.2f}%".format
        }
    ))

summary = pd.DataFrame(summary)
summary.to_csv(out / "figure3_typing_coverage.csv", index=False)

print("\nTYPING COVERAGE SUMMARY")
print(summary.to_string(index=False, formatters={
    "coverage_percent": "{:.2f}%".format
}))

print("\nSource tables saved in:", out)
