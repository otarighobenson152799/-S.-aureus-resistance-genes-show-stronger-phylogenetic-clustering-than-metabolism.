#!/usr/bin/env python3

from pathlib import Path
import re
import warnings

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import pdist

warnings.filterwarnings("ignore")

# ==========================================================
# SETTINGS
# ==========================================================

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"

AMR_DIR = ROOT / "results/amrfinder"
PASSING_FILE = ROOT / "results/checkm2/passing_genomes.txt"

OUT = ROOT / "figures"
SOURCE = OUT / "source_data"

SOURCE.mkdir(parents=True, exist_ok=True)

N_EXPECTED = 3699
TOP_N = 20

# ==========================================================
# 1. LOAD VERIFIED GENOME COLLECTION
# ==========================================================

genomes = sorted({
    x.strip()
    for x in PASSING_FILE.read_text().splitlines()
    if x.strip()
})

N = len(genomes)

if N != N_EXPECTED:
    raise ValueError(
        f"Expected {N_EXPECTED} genomes, found {N}"
    )

print("=" * 70)
print("FIGURE 2 V2: REVISED AMR LANDSCAPE")
print("=" * 70)
print("Verified genomes:", N)

# ==========================================================
# 2. READ AMRFINDER OUTPUT
# ==========================================================

all_records = []
missing = []
failed = []

for i, genome in enumerate(genomes, 1):

    filepath = AMR_DIR / f"{genome}.tsv"

    if not filepath.exists():
        missing.append(genome)
        continue

    try:
        df = pd.read_csv(
            filepath,
            sep="\t",
            low_memory=False
        )

        if df.empty:
            continue

        required = {
            "Type",
            "Element symbol",
            "Element name",
            "Class"
        }

        if not required.issubset(df.columns):
            failed.append(genome)
            continue

        # Only AMR records; exclude virulence and other categories
        df = df[
            df["Type"].astype(str).str.strip().str.upper() == "AMR"
        ].copy()

        if df.empty:
            continue

        df["genome"] = genome

        all_records.append(
            df[
                [
                    "genome",
                    "Element symbol",
                    "Element name",
                    "Class",
                    "Subclass"
                ]
            ]
        )

    except Exception as error:
        print(f"WARNING: {genome}: {error}")
        failed.append(genome)

    if i % 500 == 0:
        print(f"Processed {i}/{N} genomes")

if missing:
    raise RuntimeError(
        f"Missing AMRFinder files: {len(missing)}"
    )

if failed:
    raise RuntimeError(
        f"Unreadable or incomplete AMRFinder files: {len(failed)}"
    )

if not all_records:
    raise RuntimeError("No AMR records found.")

amr = pd.concat(all_records, ignore_index=True)

# Clean gene names
amr["Element symbol"] = (
    amr["Element symbol"].astype("string").str.strip()
)

amr = amr[
    amr["Element symbol"].notna()
    & amr["Element symbol"].ne("")
].copy()

# ==========================================================
# 3. BUILD BINARY AMR GENE MATRIX
# ==========================================================

gene_matrix = pd.crosstab(
    amr["Element symbol"],
    amr["genome"]
)

gene_matrix = gene_matrix.reindex(
    columns=genomes,
    fill_value=0
)

gene_matrix = (gene_matrix > 0).astype(np.uint8)

gene_prevalence = pd.DataFrame({
    "AMR_gene": gene_matrix.index,
    "genomes_with_gene": gene_matrix.sum(axis=1).values
})

gene_prevalence["prevalence_percent"] = (
    gene_prevalence["genomes_with_gene"] / N * 100
)

gene_prevalence = gene_prevalence.sort_values(
    ["genomes_with_gene", "AMR_gene"],
    ascending=[False, True]
).reset_index(drop=True)

# ==========================================================
# 4. SPLIT COMPOSITE RESISTANCE CLASS ANNOTATIONS
# ==========================================================

class_records = amr[
    ["genome", "Class"]
].dropna().copy()

class_records["Class"] = (
    class_records["Class"].astype(str).str.strip()
)

class_records = class_records[
    class_records["Class"].ne("")
]

# AMRFinder may report multiple classes separated by "/".
# Split them so each individual class is counted separately.
class_records["Class"] = class_records["Class"].str.split("/")

class_records = class_records.explode("Class")

class_records["Class"] = (
    class_records["Class"].astype(str).str.strip()
)

class_records = class_records[
    class_records["Class"].ne("")
]

# Count each individual class once per genome
class_matrix = pd.crosstab(
    class_records["Class"],
    class_records["genome"]
)

class_matrix = class_matrix.reindex(
    columns=genomes,
    fill_value=0
)

class_matrix = (class_matrix > 0).astype(np.uint8)

class_prevalence = pd.DataFrame({
    "AMR_class": class_matrix.index,
    "genomes_with_class": class_matrix.sum(axis=1).values
})

class_prevalence["prevalence_percent"] = (
    class_prevalence["genomes_with_class"] / N * 100
)

class_prevalence = class_prevalence.sort_values(
    ["genomes_with_class", "AMR_class"],
    ascending=[False, True]
).reset_index(drop=True)

# ==========================================================
# 5. SAVE SOURCE DATA
# ==========================================================

gene_prevalence.to_csv(
    SOURCE / "figure2_v2_gene_prevalence.csv",
    index=False
)

class_prevalence.to_csv(
    SOURCE / "figure2_v2_class_prevalence.csv",
    index=False
)

gene_matrix.to_csv(
    SOURCE / "figure2_v2_gene_presence_absence.csv"
)

class_matrix.to_csv(
    SOURCE / "figure2_v2_class_presence_absence.csv"
)

amr.to_csv(
    SOURCE / "figure2_v2_amr_records.csv",
    index=False
)

# ==========================================================
# 6. PREPARE TOP 20 GENE HEATMAP
# ==========================================================

top_genes = gene_prevalence.head(TOP_N)["AMR_gene"].tolist()

heatmap = gene_matrix.loc[top_genes, genomes].copy()

# Cluster genomes by Jaccard distance based on the top 20 genes.
# This groups genomes with similar AMR profiles.
genome_profiles = heatmap.T.to_numpy(dtype=np.uint8)

print("\nClustering genome AMR profiles...")

distances = pdist(
    genome_profiles,
    metric="jaccard"
)

# Replace undefined distances between identical all-zero profiles
# with zero, if any occur.
distances = np.nan_to_num(
    distances,
    nan=0.0,
    posinf=1.0,
    neginf=0.0
)

tree = linkage(
    distances,
    method="average",
    optimal_ordering=False
)

order = leaves_list(tree)

ordered_genomes = [
    genomes[i] for i in order
]

heatmap = heatmap[ordered_genomes]

# Save clustered heatmap source data
heatmap.to_csv(
    SOURCE / "figure2_v2_clustered_heatmap_data.csv"
)

pd.DataFrame({
    "clustered_position": range(1, N + 1),
    "genome_accession": ordered_genomes
}).to_csv(
    SOURCE / "figure2_v2_heatmap_genome_order.csv",
    index=False
)

# ==========================================================
# 7. PUBLICATION STYLE
# ==========================================================

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.labelsize": 10,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 150,
    "savefig.dpi": 600,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})

# ==========================================================
# 8. CREATE THREE-PANEL FIGURE
# ==========================================================

fig = plt.figure(figsize=(16, 11))

gs = fig.add_gridspec(
    2, 2,
    height_ratios=[1, 1.25],
    hspace=0.40,
    wspace=0.40,
    left=0.09,
    right=0.97,
    top=0.89,
    bottom=0.10
)

ax_a = fig.add_subplot(gs[0, 0])
ax_b = fig.add_subplot(gs[0, 1])
ax_c = fig.add_subplot(gs[1, :])

# ----------------------------------------------------------
# PANEL A: TOP 20 AMR GENES
# ----------------------------------------------------------

plot_a = gene_prevalence.head(TOP_N).sort_values(
    "prevalence_percent"
)

y = np.arange(len(plot_a))

bars = ax_a.barh(
    y,
    plot_a["prevalence_percent"],
    height=0.72,
    color="#2878A8",
    edgecolor="none"
)

ax_a.set_yticks(y)
ax_a.set_yticklabels(plot_a["AMR_gene"].astype(str))

ax_a.set_xlabel("Genomes carrying gene (%)")
ax_a.set_ylabel("AMR determinant")
ax_a.set_title("A. Prevalence of AMR determinants", pad=12)

ax_a.set_xlim(
    0,
    min(110, max(10, plot_a["prevalence_percent"].max() * 1.20))
)

ax_a.grid(
    axis="x",
    linestyle=":",
    alpha=0.35
)

ax_a.set_axisbelow(True)

for bar, count, percentage in zip(
    bars,
    plot_a["genomes_with_gene"],
    plot_a["prevalence_percent"]
):
    ax_a.text(
        bar.get_width() + 0.7,
        bar.get_y() + bar.get_height() / 2,
        f"{int(count):,} ({percentage:.1f}%)",
        va="center",
        ha="left",
        fontsize=7.5
    )

# ----------------------------------------------------------
# PANEL B: INDIVIDUAL RESISTANCE CLASSES
# ----------------------------------------------------------

plot_b = class_prevalence.sort_values(
    "prevalence_percent"
)

y = np.arange(len(plot_b))

bars = ax_b.barh(
    y,
    plot_b["prevalence_percent"],
    height=0.72,
    color="#D28B36",
    edgecolor="none"
)

ax_b.set_yticks(y)
ax_b.set_yticklabels(plot_b["AMR_class"].astype(str))

ax_b.set_xlabel("Genomes carrying class-associated genes (%)")
ax_b.set_ylabel("Resistance class")
ax_b.set_title("B. Prevalence by individual resistance class", pad=12)

ax_b.set_xlim(
    0,
    min(110, max(10, plot_b["prevalence_percent"].max() * 1.20))
)

ax_b.grid(
    axis="x",
    linestyle=":",
    alpha=0.35
)

ax_b.set_axisbelow(True)

for bar, count, percentage in zip(
    bars,
    plot_b["genomes_with_class"],
    plot_b["prevalence_percent"]
):
    ax_b.text(
        bar.get_width() + 0.7,
        bar.get_y() + bar.get_height() / 2,
        f"{int(count):,} ({percentage:.1f}%)",
        va="center",
        ha="left",
        fontsize=7
    )

# ----------------------------------------------------------
# PANEL C: CLUSTERED PRESENCE/ABSENCE HEATMAP
# ----------------------------------------------------------

matrix = heatmap.to_numpy(dtype=np.uint8)

cmap = ListedColormap([
    "#F1F3F5",   # Absent
    "#236B8E"    # Present
])

image = ax_c.imshow(
    matrix,
    aspect="auto",
    interpolation="nearest",
    cmap=cmap,
    vmin=0,
    vmax=1
)

ax_c.set_title(
    "C. Clustered AMR gene profiles across 3,699 genomes",
    pad=12
)

ax_c.set_ylabel("AMR determinant")
ax_c.set_xlabel(
    "Genomes (hierarchically ordered using Jaccard distance)"
)

ax_c.set_yticks(np.arange(len(top_genes)))
ax_c.set_yticklabels(top_genes)

# No crowded accession labels
ax_c.set_xticks([])

ax_c.legend(
    handles=[
        Patch(
            facecolor="#236B8E",
            label="Gene detected"
        ),
        Patch(
            facecolor="#F1F3F5",
            edgecolor="#CCCCCC",
            label="Gene not detected"
        )
    ],
    loc="upper center",
    bbox_to_anchor=(0.5, -0.15),
    ncol=2,
    frameon=False
)

# ==========================================================
# 9. FIGURE TITLE AND FOOTNOTE
# ==========================================================

fig.suptitle(
    "Genotypic antimicrobial resistance landscape of "
    "3,699 Staphylococcus aureus genomes",
    fontsize=16,
    fontweight="bold"
)

fig.text(
    0.5,
    0.035,
    "AMR gene and class prevalence calculated using all "
    "3,699 genomes as the denominator. "
    "Class annotations separated at '/' delimiters.",
    ha="center",
    fontsize=8
)

# ==========================================================
# 10. EXPORT
# ==========================================================

png = OUT / "main" / "Figure2_AMR_landscape_v2.png"
pdf = OUT / "pdf" / "Figure2_AMR_landscape_v2.pdf"
svg = OUT / "svg" / "Figure2_AMR_landscape_v2.svg"

fig.savefig(
    png,
    dpi=600,
    bbox_inches="tight",
    facecolor="white"
)

fig.savefig(
    pdf,
    bbox_inches="tight",
    facecolor="white"
)

fig.savefig(
    svg,
    bbox_inches="tight",
    facecolor="white"
)

plt.close(fig)

# ==========================================================
# 11. SUMMARY
# ==========================================================

print("\n" + "=" * 70)
print("FIGURE 2 V2 SUMMARY")
print("=" * 70)

print("Genomes analyzed:", N)
print("Genomes with AMR detections:", amr["genome"].nunique())
print("Unique AMR determinants:", len(gene_prevalence))
print("Individual resistance classes:", len(class_prevalence))
print("AMR records:", len(amr))

print("\nTOP 20 AMR DETERMINANTS")
print(gene_prevalence.head(20).to_string(index=False))

print("\nINDIVIDUAL RESISTANCE CLASSES")
print(class_prevalence.to_string(index=False))

print("\nOUTPUTS")
print(png)
print(pdf)
print(svg)

print("\nSOURCE DATA DIRECTORY")
print(SOURCE)

print("\nFigure 2 V2 completed.")
print("=" * 70)
