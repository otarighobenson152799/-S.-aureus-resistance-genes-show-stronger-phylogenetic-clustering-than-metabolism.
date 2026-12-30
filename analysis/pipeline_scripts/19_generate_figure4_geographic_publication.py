from pathlib import Path
import pandas as pd
import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"
DATA = ROOT / "figures/source_data/figure4_cleaned_data.csv"
OUT = ROOT / "figures"

for folder in ["main", "pdf", "svg", "source_data"]:
    (OUT / folder).mkdir(parents=True, exist_ok=True)

df = pd.read_csv(DATA)

# -------------------------------------------------------
# 1. Prepare country data
# -------------------------------------------------------
country = df["country_figure4"].dropna().astype(str).str.strip()

country_counts = country.value_counts().rename_axis(
    "country"
).reset_index(name="genomes")

# Harmonize names to Natural Earth country names
country_aliases = {
    "United States": "United States of America",
    "Russian Federation": "Russia",
    "Tanzania": "United Republic of Tanzania",
    "Czech Republic": "Czechia",
    "South Korea": "South Korea",
    "North Korea": "North Korea",
    "Taiwan": "Taiwan",
    "United Kingdom": "United Kingdom",
    "The Netherlands": "Netherlands",
}

country_counts["map_country"] = (
    country_counts["country"].replace(country_aliases)
)

# Natural Earth country boundaries
world_url = (
    "https://naturalearth.s3.amazonaws.com/"
    "110m_cultural/ne_110m_admin_0_countries.zip"
)

world = gpd.read_file(world_url)

world = world.rename(columns={"ADMIN": "map_country"})

world_data = world.merge(
    country_counts,
    on="map_country",
    how="left"
)

world_data["genomes"] = world_data["genomes"].fillna(0)

# Validate geographic matching
available_countries = set(world["map_country"].dropna())

unmatched = country_counts[
    ~country_counts["map_country"].isin(available_countries)
]

matched_count = len(country_counts) - len(unmatched)

print("\\nCOUNTRY MAPPING VALIDATION")
print("=" * 50)
print(f"Mapped categories: {matched_count}/{len(country_counts)}")
print(f"Unmatched categories: {len(unmatched)}")

if not unmatched.empty:
    print("\\nUnmatched categories:")
    print(unmatched[["country", "genomes"]].to_string(index=False))

print(
    "\\nGenomes represented on map:",
    int(world_data["genomes"].sum())
)

# -------------------------------------------------------
# 2. Prepare temporal data
# -------------------------------------------------------
df["year"] = pd.to_numeric(
    df["year_figure4"], errors="coerce"
)

# Exclude default/invalid year 1900
df.loc[df["year"] == 1900, "year"] = np.nan

df.loc[
    (df["year"] < 1901) | (df["year"] > 2026),
    "year"
] = np.nan

df["year"] = df["year"].astype("Int64")

# Group hosts into broad categories
host = df["host_figure4"].fillna("Other / unresolved")

animal_hosts = [
    "Dog", "Cattle", "Camel", "Pig", "Sheep",
    "Cat", "Macaque", "Horse"
]

df["host_group"] = np.where(
    host == "Human",
    "Human",
    np.where(
        host.isin(animal_hosts),
        "Animal",
        "Other / unresolved"
    )
)

temporal = (
    df.dropna(subset=["year"])
    .groupby(["year", "host_group"])
    .size()
    .unstack(fill_value=0)
    .sort_index()
)

for group in ["Human", "Animal", "Other / unresolved"]:
    if group not in temporal.columns:
        temporal[group] = 0

temporal = temporal[
    ["Human", "Animal", "Other / unresolved"]
]

# -------------------------------------------------------
# 3. Host distribution
# -------------------------------------------------------
host_counts = df["host_group"].value_counts()

# Detailed host categories
detailed_host_counts = (
    df["host_figure4"]
    .fillna("Other / unresolved")
    .value_counts()
)

# -------------------------------------------------------
# 4. Save source data
# -------------------------------------------------------
country_counts.to_csv(
    OUT / "source_data/figure4_country_map_counts.csv",
    index=False
)

temporal.to_csv(
    OUT / "source_data/figure4_annual_host_counts.csv"
)

host_counts.to_csv(
    OUT / "source_data/figure4_host_group_counts.csv"
)

detailed_host_counts.to_csv(
    OUT / "source_data/figure4_detailed_host_counts.csv"
)

# -------------------------------------------------------
# 5. Publication-style plotting
# -------------------------------------------------------
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})

fig = plt.figure(figsize=(16, 12))

gs = fig.add_gridspec(
    2, 2,
    height_ratios=[1.05, 1],
    hspace=0.32,
    wspace=0.25
)

axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[1, 0])
axD = fig.add_subplot(gs[1, 1])

# A. Global choropleth
world_data.plot(
    column="genomes",
    cmap="YlGnBu",
    linewidth=0.35,
    edgecolor="#555555",
    legend=True,
    missing_kwds={
        "color": "#eeeeee",
        "edgecolor": "#aaaaaa",
        "label": "No genomes recorded"
    },
    legend_kwds={
        "label": "Number of genomes",
        "shrink": 0.65
    },
    ax=axA
)

axA.set_title(
    "A. Geographic distribution of genomes",
    loc="left",
    fontweight="bold"
)
axA.set_axis_off()

# B. Top 15 countries
top = country_counts.head(15).sort_values("genomes")

axB.barh(
    top["country"],
    top["genomes"],
    edgecolor="black",
    linewidth=0.35
)

axB.set_title(
    "B. Top 15 countries",
    loc="left",
    fontweight="bold"
)
axB.set_xlabel("Number of genomes")
axB.grid(axis="x", alpha=0.2)
axB.set_axisbelow(True)

for i, value in enumerate(top["genomes"]):
    axB.text(
        value + max(top["genomes"]) * 0.012,
        i,
        f"{int(value):,}",
        va="center",
        fontsize=8
    )

# C. Annual stacked bar chart
colors = ["#2878A5", "#E69F00", "#999999"]

temporal.plot(
    kind="bar",
    stacked=True,
    ax=axC,
    color=colors,
    width=0.85,
    edgecolor="white",
    linewidth=0.2
)

axC.set_title(
    "C. Annual collection by host group",
    loc="left",
    fontweight="bold"
)
axC.set_xlabel("Collection year")
axC.set_ylabel("Number of genomes")
axC.legend(
    title="Host group",
    frameon=False,
    fontsize=8
)
axC.grid(axis="y", alpha=0.2)
axC.set_axisbelow(True)

# Reduce crowded year labels
ticks = axC.get_xticks()
labels = [int(x) for x in temporal.index]
axC.set_xticks(ticks[::2])
axC.set_xticklabels(
    labels[::2],
    rotation=45,
    ha="right"
)

# D. Host distribution
host_plot = host_counts.sort_values()

axD.barh(
    host_plot.index,
    host_plot.values,
    edgecolor="black",
    linewidth=0.35
)

axD.set_title(
    "D. Host distribution",
    loc="left",
    fontweight="bold"
)
axD.set_xlabel("Number of genomes")
axD.grid(axis="x", alpha=0.2)
axD.set_axisbelow(True)

for i, value in enumerate(host_plot.values):
    axD.text(
        value + max(host_plot.values) * 0.012,
        i,
        f"{int(value):,}",
        va="center",
        fontsize=9
    )

fig.suptitle(
    "Global Geographic and Temporal Distribution "
    "of 3,699 Staphylococcus aureus Genomes",
    fontsize=16,
    fontweight="bold",
    y=0.98
)

fig.text(
    0.5, 0.015,
    "Country counts describe the composition of the study collection, "
    "not global prevalence. Records with default year 1900 were excluded.",
    ha="center",
    fontsize=8
)

fig.subplots_adjust(
    top=0.92,
    bottom=0.08,
    left=0.10,
    right=0.96
)

# Export
fig.savefig(
    OUT / "main/Figure4_geographic_publication.png",
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    OUT / "pdf/Figure4_geographic_publication.pdf",
    bbox_inches="tight"
)

fig.savefig(
    OUT / "svg/Figure4_geographic_publication.svg",
    bbox_inches="tight"
)

plt.close(fig)

print("\nFigure 4 generated successfully.")
print("Country categories:", len(country_counts))
print("Countries mapped:", int((world_data["genomes"] > 0).sum()))
print("Valid collection years:", int(df["year"].notna().sum()))

print("\nHost groups:")
print(host_counts.to_string())

print("\nOutput:")
print(OUT / "main/Figure4_geographic_publication.png")
