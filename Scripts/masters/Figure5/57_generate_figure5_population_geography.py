#!/usr/bin/env python3
"""Figure 5 — population structure + corrected geography."""
from pathlib import Path
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
SRC = ROOT / "figures" / "source_data"; MAIN = ROOT / "figures" / "main"
PDF = ROOT / "figures" / "pdf"; SVG = ROOT / "figures" / "svg"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10.4, "axes.labelsize": 11.0,
    "axes.titlesize": 12.0, "axes.titleweight": "bold",
    "xtick.labelsize": 10.0, "ytick.labelsize": 10.0, "legend.fontsize": 9.6,
    "axes.linewidth": 1.8, "xtick.major.width": 1.5, "ytick.major.width": 1.5, "xtick.major.size": 5.0, "ytick.major.size": 5.0,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "savefig.dpi": 600, "figure.dpi": 150,
})

N = 3699
cc = pd.read_csv(SRC / "figure5_mlst_cc_clean_counts.csv")
st = pd.read_csv(SRC / "figure5_mlst_st_clean_counts.csv", dtype={"type": str})
spa = pd.read_csv(SRC / "figure5_spa_type_clean_counts.csv", dtype={"type": str})
coverage = pd.read_csv(SRC / "figure5_typing_coverage.csv")
countries = pd.read_csv(SRC / "figure5_country_map_counts.csv")
annual = pd.read_csv(SRC / "figure5_annual_host_counts.csv")
host = pd.read_csv(SRC / "figure5_host_group_counts.csv")
cc_top = cc.nlargest(15, "genomes").sort_values("genomes")
st_top = st.nlargest(20, "genomes").sort_values("genomes")
spa_top = spa.nlargest(20, "genomes").sort_values("genomes")
for t in (cc_top, st_top, spa_top):
    t["percent_all_genomes"] = t.genomes / N * 100

world = gpd.read_file("https://naturalearth.s3.amazonaws.com/50m_cultural/ne_50m_admin_0_countries.zip")
world = world.rename(columns={"ADMIN": "map_country"})
world_data = world.merge(countries[["map_country", "genomes"]], on="map_country", how="left")
world_data["genomes"] = world_data["genomes"].fillna(0)
world_data["genomes_plot"] = world_data["genomes"].replace(0, np.nan)

fig = plt.figure(figsize=(16, 20))
outer = GridSpec(4, 2, figure=fig, left=0.10, right=0.97, top=0.935, bottom=0.075,
                 hspace=0.38, wspace=0.30, height_ratios=[1, 1, 1.05, 0.95])


def ptitle(ax, letter, title):
    ax.set_title(f"{letter}. {title}", loc="left", x=0.0, fontsize=11.5)


def barpanel(ax, table, label_col, title, letter, xmax_mult=1.30):
    bars = ax.barh(table[label_col], table.percent_all_genomes, height=0.70,
                   color="#2C7FB8", edgecolor="none")
    ptitle(ax, letter, title)
    ax.set_xlabel("All genomes (%)"); ax.set_ylabel("")
    ax.grid(axis="x", alpha=0.22); ax.set_axisbelow(True)
    m = table.percent_all_genomes.max(); ax.set_xlim(0, m * xmax_mult)
    for bar, count, pct in zip(bars, table.genomes, table.percent_all_genomes):
        ax.text(bar.get_width() + m * 0.015, bar.get_y() + bar.get_height() / 2,
                f"{count:,} ({pct:.1f}%)", va="center", fontsize=8.2)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# A/B/C population
axA = fig.add_subplot(outer[0, 0]); barpanel(axA, cc_top, "type", "Clonal-complex distribution", "A")
axB = fig.add_subplot(outer[0, 1]); barpanel(axB, st_top, "type", "MLST sequence-type distribution", "B")
axC = fig.add_subplot(outer[1, 0]); barpanel(axC, spa_top, "type", "spa-type distribution", "C")
# D coverage
axD = fig.add_subplot(outer[1, 1])
labels = ["MLST sequence type", "Clonal complex", "spa type"]
assigned = coverage.set_index("typing_method").loc[["mlst_st", "mlst_cc", "spa_type"], "assigned"].to_numpy()
missing = coverage.set_index("typing_method").loc[["mlst_st", "mlst_cc", "spa_type"], "unassigned"].to_numpy()
ap = assigned / N * 100; mp = missing / N * 100; y = np.arange(3)
axD.barh(y, ap, label="Assigned", height=0.55, color="#2C7FB8")
axD.barh(y, mp, left=ap, label="Unassigned", height=0.55, color="#E69F00")
axD.set_yticks(y); axD.set_yticklabels(labels); axD.invert_yaxis(); axD.set_xlim(0, 112)
axD.set_xlabel("Genomes (%)"); ptitle(axD, "D", "Population-typing coverage (n=3,699)")
axD.grid(axis="x", alpha=0.22); axD.set_axisbelow(True); axD.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.12), ncol=2, borderaxespad=0)
for i in range(3):
    axD.text(ap[i] / 2, i, f"{assigned[i]:,}\n{ap[i]:.1f}%", ha="center", va="center", fontsize=8.0, color="white", fontweight="bold")
    axD.text(ap[i] + mp[i] / 2, i, f"{missing[i]:,}", ha="center", va="center", fontsize=8.0)
axD.spines["top"].set_visible(False); axD.spines["right"].set_visible(False)

# E map
axE = fig.add_subplot(outer[2, 0])
world_data.plot(column="genomes_plot", cmap="YlGnBu", linewidth=0.3, edgecolor="#666666", legend=True,
                missing_kwds={"color": "#EAEAEA", "edgecolor": "#aaaaaa", "label": "0 genomes recorded"},
                legend_kwds={"label": "Number of genomes", "shrink": 0.65}, ax=axE)
ptitle(axE, "E", "Study-collection geography (n=3,369 with country)")
axE.set_axis_off()
# F top countries
axF = fig.add_subplot(outer[2, 1])
top = countries.head(15).sort_values("genomes")
axF.barh(top.country, top.genomes, color="#1F6F8B", height=0.70)
for i, v in enumerate(top.genomes):
    axF.text(v + max(top.genomes) * 0.012, i, f"{int(v):,}", va="center", fontsize=8.2)
ptitle(axF, "F", "Top 15 countries")
axF.set_xlabel("Number of genomes"); axF.grid(axis="x", alpha=0.22); axF.set_axisbelow(True)
axF.set_xlim(0, max(top.genomes) * 1.18)
axF.spines["top"].set_visible(False); axF.spines["right"].set_visible(False)
# G annual
axG = fig.add_subplot(outer[3, 0])
pivot = annual.pivot(index="year", columns="host_group_corrected", values="genomes").fillna(0)
order = [c for c in ["Human", "Animal", "Other / unresolved"] if c in pivot.columns]
pivot = pivot[order]
pivot.plot(kind="bar", stacked=True, ax=axG, color={"Human": "#2C7FB8", "Animal": "#E69F00", "Other / unresolved": "#999999"},
           width=0.85, edgecolor="white", linewidth=0.2, legend=True)
ptitle(axG, "G", "Annual collection by host (n=3,321 with year)")
axG.set_xlabel("Collection year"); axG.set_ylabel("Number of genomes")
axG.legend(title="Host group", frameon=False, fontsize=8); axG.grid(axis="y", alpha=0.2); axG.set_axisbelow(True)
years = [int(x) for x in pivot.index]
want = [1910, 1920, 1930, 1940, 1950, 1960, 1970, 1980, 1990, 2000, 2010, 2020, 2025]
pos = [years.index(y) for y in want if y in years]
axG.set_xticks(pos); axG.set_xticklabels([str(years[p]) for p in pos], rotation=45, ha="right")
axG.spines["top"].set_visible(False); axG.spines["right"].set_visible(False)
# H host
axH = fig.add_subplot(outer[3, 1])
hp = host.sort_values("genomes")
colors = {"Human": "#2C7FB8", "Animal": "#E69F00", "Other / unresolved": "#999999"}
axH.barh(hp.host_group, hp.genomes, color=[colors.get(x, "#999999") for x in hp.host_group], height=0.60)
for i, v in enumerate(hp.genomes):
    axH.text(v + max(hp.genomes) * 0.012, i, f"{int(v):,}", va="center", fontsize=8.5)
ptitle(axH, "H", "Host distribution (n=3,699)")
axH.set_xlabel("Number of genomes"); axH.grid(axis="x", alpha=0.22); axH.set_axisbelow(True)
axH.set_xlim(0, max(hp.genomes) * 1.18)
axH.spines["top"].set_visible(False); axH.spines["right"].set_visible(False)

fig.suptitle("Population structure, molecular typing and study-collection geography of 3,699 Staphylococcus aureus genomes",
             fontsize=16.5, fontweight="bold", y=0.978)
fig.text(0.10, 0.014,
         "A–C percentages use all 3,699 genomes; A–C show the 15/20 most frequent categories; unassigned/placeholder typing is excluded from rankings and shown in D.\n"
         "E excludes 330 genomes with no country (324 missing + 6 restricted access); French Guiana is mapped with France. "
         "G excludes 378 genomes with missing/1900 year. Country counts describe this study collection, not global prevalence.",
         ha="left", va="bottom", fontsize=7.6, color="#444444", wrap=True)
out = MAIN / "Figure5_population_geography.png"
fig.savefig(out, bbox_inches="tight", facecolor="white")
fig.savefig(PDF / "Figure5_population_geography.pdf", bbox_inches="tight", facecolor="white")
fig.savefig(SVG / "Figure5_population_geography.svg", bbox_inches="tight", facecolor="white")
print("saved", out)
