#!/usr/bin/env python3

from pathlib import Path
import re
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))

PASSING = ROOT / "results/checkm2/passing_genomes.txt"
QUALITY = ROOT / "results/checkm2/quality_report.tsv"
METADATA = ROOT / "metadata/all_genomes.tsv"

OUT = ROOT / "figures"

# --------------------------------------------------
# 1. Load the verified genome collection
# --------------------------------------------------

passing = {
    x.strip()
    for x in PASSING.read_text().splitlines()
    if x.strip()
}

if len(passing) != 3699:
    raise ValueError(f"Expected 3699 genomes; found {len(passing)}")

def short_accession(x):
    return "_".join(str(x).split("_")[:2])

passing_short = {short_accession(x) for x in passing}

# --------------------------------------------------
# 2. Load CheckM2 quality data
# --------------------------------------------------

quality = pd.read_csv(QUALITY, sep="\t", low_memory=False)

quality["accession"] = quality["Name"].map(short_accession)

quality = quality[
    quality["Name"].astype(str).isin(passing)
].copy()

if quality["accession"].nunique() != 3699:
    raise ValueError(
        f"CheckM2 contains {quality['accession'].nunique()} "
        "unique retained accessions, not 3699."
    )

numeric_columns = [
    "Completeness",
    "Contamination",
    "Genome_Size",
    "GC_Content",
    "Contig_N50"
]

for col in numeric_columns:
    quality[col] = pd.to_numeric(quality[col], errors="coerce")

# --------------------------------------------------
# 3. Load and filter metadata
# --------------------------------------------------

metadata = pd.read_csv(
    METADATA,
    sep="\t",
    low_memory=False
)

metadata["accession"] = metadata["accession"].astype(str)

metadata = metadata[
    metadata["accession"].isin(passing_short)
].copy()

metadata = metadata.drop_duplicates("accession")

if metadata["accession"].nunique() != 3699:
    raise ValueError(
        "Metadata does not contain exactly 3699 unique retained genomes."
    )

# --------------------------------------------------
# 4. Merge datasets
# --------------------------------------------------

data = quality.merge(
    metadata[["accession", "country", "year", "host", "source"]],
    on="accession",
    how="left",
    validate="one_to_one"
)

data.to_csv(
    OUT / "source_data" / "figure1_genome_quality_data.csv",
    index=False
)

# --------------------------------------------------
# 5. Plotting settings
# --------------------------------------------------

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.labelsize": 10,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "figure.dpi": 150,
    "savefig.dpi": 600,
    "axes.spines.top": False,
    "axes.spines.right": False
})

fig, axes = plt.subplots(
    2, 3,
    figsize=(15, 9)
)

fig.subplots_adjust(
    hspace=0.38,
    wspace=0.30,
    top=0.90,
    bottom=0.10
)

# --------------------------------------------------
# A. Genome size
# --------------------------------------------------

ax = axes[0, 0]

values = data["Genome_Size"].dropna()

# Convert bp to Mb when values are in bp
if values.median() > 100000:
    values = values / 1_000_000

ax.hist(values, bins=35, edgecolor="black", linewidth=0.5)
ax.set_title("A. Genome size")
ax.set_xlabel("Genome size (Mb)")
ax.set_ylabel("Number of genomes")

# --------------------------------------------------
# B. GC content
# --------------------------------------------------

ax = axes[0, 1]

gc_values = data["GC_Content"].dropna()
if gc_values.median() < 1:
    gc_values = gc_values * 100

ax.hist(
    gc_values,
    bins=35,
    edgecolor="black",
    linewidth=0.5
)

ax.set_title("B. GC content")
ax.set_xlabel("GC content (%)")
ax.set_ylabel("Number of genomes")

# --------------------------------------------------
# C. Contig N50
# --------------------------------------------------

ax = axes[0, 2]

values = data["Contig_N50"].dropna()

if values.median() > 1000:
    values = values / 1000

ax.hist(values, bins=35, edgecolor="black", linewidth=0.5)
ax.set_title("C. Assembly continuity")
ax.set_xlabel("Contig N50 (kb)")
ax.set_ylabel("Number of genomes")

# --------------------------------------------------
# D. Completeness
# --------------------------------------------------

ax = axes[1, 0]

ax.hist(
    data["Completeness"].dropna(),
    bins=35,
    edgecolor="black",
    linewidth=0.5
)

ax.set_title("D. Genome completeness")
ax.set_xlabel("Completeness (%)")
ax.set_ylabel("Number of genomes")

# --------------------------------------------------
# E. Contamination
# --------------------------------------------------

ax = axes[1, 1]

ax.hist(
    data["Contamination"].dropna(),
    bins=35,
    edgecolor="black",
    linewidth=0.5
)

ax.set_title("E. Genome contamination")
ax.set_xlabel("Contamination (%)")
ax.set_ylabel("Number of genomes")

# --------------------------------------------------
# F. Geographic distribution
# --------------------------------------------------

ax = axes[1, 2]

countries = (
    data["country"]
    .replace("", pd.NA)
    .dropna()
    .value_counts()
    .head(15)
    .sort_values()
)

ax.barh(countries.index.astype(str), countries.values)

ax.set_title("F. Geographic distribution")
ax.set_xlabel("Number of genomes")
ax.set_ylabel("Country")

# --------------------------------------------------
# 6. Figure title and exports
# --------------------------------------------------

fig.suptitle(
    "Genome collection and quality assessment "
    "of 3,699 Staphylococcus aureus genomes",
    fontsize=16,
    fontweight="bold"
)

SUPP = OUT / "supplementary"
SUPP.mkdir(parents=True, exist_ok=True)

fig.savefig(
    SUPP / "FigureS1_genome_quality.png",
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    SUPP / "FigureS1_genome_quality.pdf",
    bbox_inches="tight"
)

fig.savefig(
    SUPP / "FigureS1_genome_quality.svg",
    bbox_inches="tight"
)

plt.close(fig)

# --------------------------------------------------
# 7. Print summary statistics
# --------------------------------------------------

print("\n" + "=" * 65)
print("FIGURE 1 DATA SUMMARY")
print("=" * 65)

print("Verified genomes:", len(data))

for col in numeric_columns:
    print(f"\n{col}")
    print(data[col].describe().round(3).to_string())

print("\nCountries represented:", data["country"].nunique())
print("Genomes with country information:", data["country"].notna().sum())

print("\nFIGURE FILES GENERATED:")
print(SUPP / "FigureS1_genome_quality.png")
print(SUPP / "FigureS1_genome_quality.pdf")
print(SUPP / "FigureS1_genome_quality.svg")
print(OUT / "source_data/figure1_genome_quality_data.csv")

print("\nFigure 1 generation completed.")
