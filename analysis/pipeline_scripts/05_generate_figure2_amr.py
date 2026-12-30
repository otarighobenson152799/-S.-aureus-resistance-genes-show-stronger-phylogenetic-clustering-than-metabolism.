#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"

AMR_DIR = ROOT / "results/amrfinder"
PASSING_FILE = ROOT / "results/checkm2/passing_genomes.txt"
OUT = ROOT / "figures"

# =====================================================
# 1. LOAD VERIFIED GENOME COLLECTION
# =====================================================

genomes = sorted({
    x.strip()
    for x in PASSING_FILE.read_text().splitlines()
    if x.strip()
})

N = len(genomes)

if N != 3699:
    raise ValueError(f"Expected 3699 genomes; found {N}")

print("=" * 70)
print("FIGURE 2: AMR GENE LANDSCAPE")
print("=" * 70)
print(f"Retained genomes: {N}")

# =====================================================
# 2. READ AMRFINDER FILES
# =====================================================

records = []
missing_files = []

for i, genome in enumerate(genomes, 1):

    file = AMR_DIR / f"{genome}.tsv"

    if not file.exists():
        missing_files.append(genome)
        continue

    try:
        df = pd.read_csv(file, sep="\t", low_memory=False)

        if df.empty:
            continue

        required = {"Type", "Element symbol", "Class"}

        if not required.issubset(df.columns):
            raise ValueError(
                f"Required columns missing in {file.name}"
            )

        # Keep AMR records only; exclude virulence and other categories
        df = df[
            df["Type"].astype(str).str.strip().str.upper() == "AMR"
        ].copy()

        if df.empty:
            continue

        df["genome"] = genome

        records.append(
            df[["genome", "Element symbol", "Element name", "Class", "Subclass"]]
        )

    except Exception as error:
        print(f"WARNING: {genome}: {error}")

    if i % 500 == 0:
        print(f"Processed {i}/{N} genomes")

if missing_files:
    raise RuntimeError(
        f"{len(missing_files)} AMRFinder files are missing. "
        "Check file coverage before proceeding."
    )

if not records:
    raise RuntimeError("No AMR records were found.")

amr = pd.concat(records, ignore_index=True)

# Remove records without a gene symbol
amr["Element symbol"] = amr["Element symbol"].astype("string").str.strip()
amr = amr[
    amr["Element symbol"].notna()
    & amr["Element symbol"].ne("")
]

# =====================================================
# 3. CREATE GENE PRESENCE/ABSENCE MATRIX
# =====================================================

gene_matrix = pd.crosstab(
    amr["Element symbol"],
    amr["genome"]
)

# Ensure all 3699 genomes are included, including genomes
# without detected AMR genes
gene_matrix = gene_matrix.reindex(
    columns=genomes,
    fill_value=0
)

# Convert to binary presence/absence
gene_matrix = (gene_matrix > 0).astype(int)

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
)

# =====================================================
# 4. RESISTANCE CLASS PREVALENCE
# =====================================================

class_records = amr.copy()

class_records["Class"] = (
    class_records["Class"]
    .astype("string")
    .str.strip()
)

class_records = class_records[
    class_records["Class"].notna()
    & class_records["Class"].ne("")
]

# Count each resistance class once per genome
class_matrix = pd.crosstab(
    class_records["Class"],
    class_records["genome"]
)

class_matrix = class_matrix.reindex(
    columns=genomes,
    fill_value=0
)

class_matrix = (class_matrix > 0).astype(int)

class_prevalence = pd.DataFrame({
    "AMR_class": class_matrix.index,
    "genomes_with_class": class_matrix.sum(axis=1).values
})

class_prevalence["prevalence_percent"] = (
    class_prevalence["genomes_with_class"] / N * 100
)

class_prevalence = class_prevalence.sort_values(
    "genomes_with_class",
    ascending=False
)

# =====================================================
# 5. SAVE SOURCE DATA
# =====================================================

SOURCE = OUT / "source_data"
SOURCE.mkdir(parents=True, exist_ok=True)

gene_prevalence.to_csv(
    SOURCE / "figure2_amr_gene_prevalence.csv",
    index=False
)

class_prevalence.to_csv(
    SOURCE / "figure2_amr_class_prevalence.csv",
    index=False
)

gene_matrix.to_csv(
    SOURCE / "figure2_amr_gene_presence_absence.csv"
)

# Save AMR records used in the analysis
amr.to_csv(
    SOURCE / "figure2_amr_records.csv",
    index=False
)

# =====================================================
# 6. SELECT TOP 20 AMR GENES
# =====================================================

top_genes = gene_prevalence.head(20)["AMR_gene"].tolist()

heatmap_data = gene_matrix.loc[top_genes, :]

# =====================================================
# 7. PUBLICATION PLOT SETTINGS
# =====================================================

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.labelsize": 10,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "savefig.dpi": 600,
    "axes.spines.top": False,
    "axes.spines.right": False
})

fig = plt.figure(figsize=(16, 11))

gs = fig.add_gridspec(
    2, 2,
    height_ratios=[1, 1.15],
    hspace=0.38,
    wspace=0.35
)

ax1 = fig.add_subplot(gs[0, 0])
ax2 = fig.add_subplot(gs[0, 1])
ax3 = fig.add_subplot(gs[1, :])

# =====================================================
# PANEL A: TOP 20 AMR GENES
# =====================================================

plot_genes = gene_prevalence.head(20).sort_values(
    "prevalence_percent"
)

ax1.barh(
    plot_genes["AMR_gene"].astype(str),
    plot_genes["prevalence_percent"]
)

ax1.set_xlabel("Genomes carrying gene (%)")
ax1.set_ylabel("AMR gene")
ax1.set_title("A. Most prevalent AMR genes")

# =====================================================
# PANEL B: RESISTANCE CLASS PREVALENCE
# =====================================================

plot_classes = class_prevalence.sort_values(
    "prevalence_percent"
)

ax2.barh(
    plot_classes["AMR_class"].astype(str),
    plot_classes["prevalence_percent"]
)

ax2.set_xlabel("Genomes carrying class-associated genes (%)")
ax2.set_ylabel("Resistance class")
ax2.set_title("B. AMR resistance class prevalence")

# =====================================================
# PANEL C: PRESENCE/ABSENCE HEATMAP
# =====================================================

matrix = heatmap_data.to_numpy(dtype=np.uint8)

image = ax3.imshow(
    matrix,
    aspect="auto",
    interpolation="nearest",
    cmap="Greys",
    vmin=0,
    vmax=1
)

ax3.set_title(
    "C. Presence/absence of the 20 most prevalent AMR genes"
)

ax3.set_ylabel("AMR gene")
ax3.set_xlabel("Genome (3,699 genomes; ordered by accession)")

ax3.set_yticks(range(len(top_genes)))
ax3.set_yticklabels(top_genes)

# Avoid displaying thousands of crowded accession labels
ax3.set_xticks([])

# =====================================================
# 8. EXPORT FIGURES
# =====================================================

fig.suptitle(
    "Antimicrobial resistance gene landscape in "
    "3,699 Staphylococcus aureus genomes",
    fontsize=16,
    fontweight="bold",
    y=0.98
)

fig.savefig(
    OUT / "main" / "Figure2_AMR_landscape.png",
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    OUT / "pdf" / "Figure2_AMR_landscape.pdf",
    bbox_inches="tight"
)

fig.savefig(
    OUT / "svg" / "Figure2_AMR_landscape.svg",
    bbox_inches="tight"
)

plt.close(fig)

# =====================================================
# 9. REPORT
# =====================================================

print("\n" + "=" * 70)
print("FIGURE 2 SUMMARY")
print("=" * 70)

print("Genomes analyzed:", N)
print("Genomes with AMR detections:", amr["genome"].nunique())
print("Unique AMR genes:", len(gene_prevalence))
print("Unique AMR classes:", len(class_prevalence))
print("AMR detection records:", len(amr))

print("\nTOP 20 AMR GENES")
print(gene_prevalence.head(20).to_string(index=False))

print("\nAMR CLASS PREVALENCE")
print(class_prevalence.to_string(index=False))

print("\nOUTPUT FILES")
print(OUT / "main/Figure2_AMR_landscape.png")
print(OUT / "pdf/Figure2_AMR_landscape.pdf")
print(OUT / "svg/Figure2_AMR_landscape.svg")
print(SOURCE / "figure2_amr_gene_prevalence.csv")
print(SOURCE / "figure2_amr_class_prevalence.csv")
print(SOURCE / "figure2_amr_gene_presence_absence.csv")

print("\nFigure 2 generation completed.")
print("=" * 70)
