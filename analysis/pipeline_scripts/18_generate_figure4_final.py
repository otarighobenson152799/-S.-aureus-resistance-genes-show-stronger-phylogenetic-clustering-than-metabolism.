from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"
DATA = ROOT / "figures/source_data/figure4_geographic_temporal_metadata.csv"

OUT = ROOT / "figures"
for folder in ["main", "pdf", "svg", "source_data"]:
    (OUT / folder).mkdir(parents=True, exist_ok=True)

df = pd.read_csv(DATA)

# --------------------------------------------------
# Clean country
# --------------------------------------------------
country = df["country_clean"].astype("string").str.strip()
country = country.replace({
    "": pd.NA,
    "-": pd.NA,
    "Unknown": pd.NA
})
country_counts = country.dropna().value_counts().head(15)

# --------------------------------------------------
# Clean collection year
# --------------------------------------------------
year = pd.to_numeric(df["year_clean"], errors="coerce")
year = year.mask(year == 1900)
year = year.mask((year < 1901) | (year > 2026))
year_counts = year.dropna().astype(int).value_counts().sort_index()

# --------------------------------------------------
# Clean isolation source
# --------------------------------------------------
source = df["source_clean"].astype("string").str.strip()
source = source.replace({
    "": pd.NA,
    "-": pd.NA,
    "Unknown": pd.NA
})

source_counts = source.dropna().value_counts().head(12)

# --------------------------------------------------
# Standardize host categories
# --------------------------------------------------
host = df["host_clean"].astype("string").str.strip().str.lower()

host_map = {
    "homo sapiens": "Human",
    "homo-sapien": "Human",
    "bos taurus": "Cattle",
    "cow": "Cattle",
    "cattle": "Cattle",
    "canis lupus familiaris": "Dog",
    "dog": "Dog",
    "sus scrofa": "Pig",
    "sus scrofa domesticus": "Pig",
    "pig": "Pig",
    "ovine": "Sheep",
    "sheep": "Sheep",
    "camel": "Camel",
    "camelus dromedarius": "Camel",
    "cat": "Cat",
    "felis catus": "Cat",
    "macaca mulatta": "Macaque",
    "equus caballus": "Horse",
}

host_standard = host.map(host_map)
host_standard = host_standard.fillna("Other / unresolved")
host_counts = host_standard.value_counts()

# Save cleaned source data
clean = df.copy()
clean["country_figure4"] = country
clean["year_figure4"] = year
clean["source_figure4"] = source
clean["host_figure4"] = host_standard

clean.to_csv(
    OUT / "source_data/figure4_cleaned_data.csv",
    index=False
)

country_counts.to_csv(
    OUT / "source_data/figure4_country_counts.csv",
    header=["genomes"]
)
year_counts.to_csv(
    OUT / "source_data/figure4_year_counts.csv",
    header=["genomes"]
)
source_counts.to_csv(
    OUT / "source_data/figure4_source_counts.csv",
    header=["genomes"]
)
host_counts.to_csv(
    OUT / "source_data/figure4_host_counts.csv",
    header=["genomes"]
)

# --------------------------------------------------
# Plot
# --------------------------------------------------
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "figure.titlesize": 16,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})

fig, axes = plt.subplots(2, 2, figsize=(16, 12))
fig.subplots_adjust(
    left=0.10, right=0.97,
    top=0.90, bottom=0.09,
    hspace=0.35, wspace=0.35
)

# A: Countries
ax = axes[0, 0]
vals = country_counts.sort_values()
ax.barh(vals.index, vals.values)
ax.set_title("A. Geographic distribution")
ax.set_xlabel("Number of genomes")
ax.set_ylabel("Country")
ax.grid(axis="x", alpha=0.2)

for i, v in enumerate(vals.values):
    ax.text(v + max(vals.values)*0.01, i, f"{v:,}",
            va="center", fontsize=8)

# B: Years
ax = axes[0, 1]
ax.plot(
    year_counts.index,
    year_counts.values,
    marker="o",
    markersize=3,
    linewidth=1.8
)
ax.set_title("B. Temporal distribution")
ax.set_xlabel("Collection year")
ax.set_ylabel("Number of genomes")
ax.grid(alpha=0.25)
ax.set_xlim(1990, 2026)

# C: Isolation sources
ax = axes[1, 0]
vals = source_counts.sort_values()
ax.barh(vals.index, vals.values)
ax.set_title("C. Isolation sources")
ax.set_xlabel("Number of genomes")
ax.set_ylabel("Isolation source")
ax.grid(axis="x", alpha=0.2)

# D: Host categories
ax = axes[1, 1]
vals = host_counts.sort_values()
ax.barh(vals.index, vals.values)
ax.set_title("D. Host distribution")
ax.set_xlabel("Number of genomes")
ax.set_ylabel("Host")
ax.grid(axis="x", alpha=0.2)

fig.suptitle(
    "Geographic, Temporal, and Epidemiological Distribution "
    "of 3,699 S. aureus Genomes",
    fontweight="bold"
)

fig.text(
    0.5, 0.025,
    "Collection metadata reflect the composition of the study dataset, "
    "not global population prevalence. Invalid/default year 1900 "
    "records were excluded from the temporal analysis.",
    ha="center",
    fontsize=8
)

for fmt in ["png", "pdf", "svg"]:
    path = OUT / (
        "main/Figure4_geographic_temporal." + fmt
        if fmt == "png"
        else f"{fmt}/Figure4_geographic_temporal.{fmt}"
    )
    fig.savefig(path, dpi=600, bbox_inches="tight")

plt.close(fig)

print("\nFigure 4 generated successfully.")
print("Country records:", int(country.notna().sum()))
print("Valid year records:", int(year.notna().sum()))
print("Source records:", int(source.notna().sum()))
print("Host categories:", len(host_counts))

print("\nTop countries:")
print(country_counts.to_string())

print("\nHost categories:")
print(host_counts.to_string())

print("\nOutput:")
print(OUT / "main/Figure4_geographic_temporal.png")
