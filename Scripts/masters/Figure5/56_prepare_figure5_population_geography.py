#!/usr/bin/env python3
"""Prepare Figure 5 population + geography source tables with the known corrections."""
from pathlib import Path
import pandas as pd
import numpy as np
import geopandas as gpd

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
SRC = ROOT / "figures" / "source_data"
df = pd.read_csv(SRC / "figure4_cleaned_data.csv")

# --- corrected host groups ---
human_labels = {"Healthy human", "Homo-sapiens", "Human (neonate)"}
animal_labels = {"swine", "Taurus", "Sciurus vulgaris", "Mus musculus", "Ovis aries",
                 "Macaca assamensis", "Macaca sylvanus", "bovine", "Anas platyrhynchos domesticus",
                 "Gallas gallas domesticus", "Pteropus livingstonii", "Castor fiber (Eurasian beaver)",
                 "Bos taurus (cow)", "Bubalus bubalis", "chicken", "Bovine", "Capra aegagrus hircus",
                 "Cygnus olor", "laboratory mouse", "Equus ferus caballus", "Capra hircus", "Meles meles"}
def host_group(row):
    h = str(row.get("host_clean", "")).strip()
    if row.get("host_figure4") == "Human" or h in human_labels:
        return "Human"
    if row.get("host_figure4") in ["Dog", "Cattle", "Camel", "Pig", "Sheep", "Cat", "Macaque", "Horse"] or h in animal_labels:
        return "Animal"
    return "Other / unresolved"
df["host_group_corrected"] = df.apply(host_group, axis=1)
print("host corrected", df.host_group_corrected.value_counts().to_dict())

# --- corrected country: restricted access is not a country ---
df["country_corrected"] = df["country_figure4"].replace("restricted access", np.nan)
df["country_corrected"] = df["country_corrected"].replace("NA", np.nan)
print("missing country", int(df.country_corrected.isna().sum()))

# --- country counts ---
country = df.country_corrected.dropna().astype(str).str.strip()
cc = country.value_counts().rename_axis("country").reset_index(name="genomes")
cc.to_csv(SRC / "figure5_country_counts.csv", index=False)

# --- Geography map with 50m boundaries (110m drops small countries) ---
world_url = "https://naturalearth.s3.amazonaws.com/50m_cultural/ne_50m_admin_0_countries.zip"
world = gpd.read_file(world_url)
world = world.rename(columns={"ADMIN": "map_country"})
aliases = {"United States": "United States of America", "Russian Federation": "Russia",
           "Tanzania": "United Republic of Tanzania", "Czech Republic": "Czechia",
           "The Netherlands": "Netherlands"}
cc["map_country"] = cc.country.replace(aliases)
# French Guiana is not a separate ADMIN_0 unit in Natural Earth; include it with France
cc.loc[cc.country == "French Guiana", "map_country"] = "France"
available = set(world.map_country.dropna())
unmatched = cc[~cc.map_country.isin(available)]
print("unmatched", unmatched[["country", "genomes"]].to_string(index=False))
print("mapped genomes", int(cc[cc.map_country.isin(available)].genomes.sum()), "of", int(cc.genomes.sum()))
cc.to_csv(SRC / "figure5_country_map_counts.csv", index=False)

# --- annual host ---
df["year"] = pd.to_numeric(df.year_figure4, errors="coerce")
df.loc[df.year == 1900, "year"] = np.nan
df.loc[(df.year < 1901) | (df.year > 2026), "year"] = np.nan
annual = df.dropna(subset=["year"]).groupby(["year", "host_group_corrected"]).size().reset_index(name="genomes")
annual.to_csv(SRC / "figure5_annual_host_counts.csv", index=False)
print("annual n", int(annual.genomes.sum()), "years", annual.year.min(), annual.year.max())

# --- host distribution ---
host = df.host_group_corrected.value_counts().rename_axis("host_group").reset_index(name="genomes")
host.to_csv(SRC / "figure5_host_group_counts.csv", index=False)
print(host.to_string(index=False))

# --- population typing tables copied (same 3,699 genomes) ---
for f in ["figure3_mlst_cc_clean_counts.csv", "figure3_mlst_st_clean_counts.csv", "figure3_spa_type_clean_counts.csv", "figure3_typing_coverage.csv"]:
    pd.read_csv(SRC / f).to_csv(SRC / f.replace("figure3_", "figure5_"), index=False)
print("done")
