import pandas as pd
from pathlib import Path

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"
source = ROOT / "figures/source_data/figure2_v2_amr_records.csv"
outdir = ROOT / "figures/source_data"
outdir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(source)
df = df.dropna(subset=["genome", "Class"])

# One record per genome-gene-class combination
unique = df.drop_duplicates(
    ["genome", "Element symbol", "Class"]
).copy()

n_genomes = df["genome"].nunique()

# A. Original, unmodified AMRFinder class labels
raw = (
    unique.drop_duplicates(["genome", "Class"])
    .groupby("Class")["genome"]
    .nunique()
    .sort_values(ascending=False)
    .rename("genomes")
    .reset_index()
)

raw["percent"] = raw["genomes"] / n_genomes * 100
raw.to_csv(outdir / "amr_class_prevalence_original_labels.csv", index=False)

# B. Split slash-delimited labels for exploratory class-level summaries
exploded = unique.assign(
    normalized_class=unique["Class"].str.split("/")
).explode("normalized_class")

exploded["normalized_class"] = exploded["normalized_class"].str.strip()

split = (
    exploded.drop_duplicates(["genome", "normalized_class"])
    .groupby("normalized_class")["genome"]
    .nunique()
    .sort_values(ascending=False)
    .rename("genomes")
    .reset_index()
)

split["percent"] = split["genomes"] / n_genomes * 100
split.to_csv(outdir / "amr_class_prevalence_split_labels.csv", index=False)

print("=" * 65)
print("AMR CLASS PREVALENCE")
print("=" * 65)
print("Unique genomes:", n_genomes)

print("\nORIGINAL AMRFINDER CLASS LABELS")
print(raw.to_string(index=False, formatters={"percent": "{:.2f}%".format}))

print("\nSPLIT CLASS LABELS (EXPLORATORY)")
print(split.to_string(index=False, formatters={"percent": "{:.2f}%".format}))

print("\nSaved:")
print("amr_class_prevalence_original_labels.csv")
print("amr_class_prevalence_split_labels.csv")
