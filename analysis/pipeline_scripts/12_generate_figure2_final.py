from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from scipy.spatial.distance import pdist
from scipy.cluster.hierarchy import linkage, leaves_list

warnings.filterwarnings("ignore", category=UserWarning)

# ============================================================
# PATHS AND SETTINGS
# ============================================================

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"

AMR_FILE = ROOT / "figures/source_data/figure2_v2_amr_records.csv"
MEC_FILE = ROOT / "figures/source_data/figure2_methicillin_determinant_metadata.csv"

MAIN_DIR = ROOT / "figures/main"
PDF_DIR = ROOT / "figures/pdf"
SVG_DIR = ROOT / "figures/svg"
DATA_DIR = ROOT / "figures/source_data"

for folder in [MAIN_DIR, PDF_DIR, SVG_DIR, DATA_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

PREFIX = "Figure2_AMR_landscape_final"
N_EXPECTED = 3699

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "figure.dpi": 300,
    "savefig.dpi": 600,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})

# ============================================================
# LOAD AND VALIDATE AMRFINDER DATA
# ============================================================

if not AMR_FILE.exists():
    raise FileNotFoundError(AMR_FILE)

if not MEC_FILE.exists():
    raise FileNotFoundError(MEC_FILE)

amr = pd.read_csv(AMR_FILE)
mec = pd.read_csv(MEC_FILE)

required_amr = ["genome", "Element symbol", "Element name", "Class", "Subclass"]
missing = set(required_amr) - set(amr.columns)

if missing:
    raise ValueError(f"Missing AMRFinder columns: {missing}")

amr = amr.dropna(subset=["genome", "Element symbol", "Class"]).copy()

# Normalize assembly names to accession identifiers
amr["accession"] = amr["genome"].str.replace(
    "_genomic", "", regex=False
)

n_genomes = amr["accession"].nunique()

if n_genomes != N_EXPECTED:
    raise ValueError(
        f"Expected {N_EXPECTED} genomes, found {n_genomes}"
    )

# Unique genome-gene records
gene_records = amr.drop_duplicates(
    ["accession", "Element symbol"]
).copy()

print("=" * 70)
print("FINAL FIGURE 2: AMR LANDSCAPE")
print("=" * 70)
print(f"Genomes: {n_genomes:,}")
print(f"Original AMRFinder records: {len(amr):,}")
print(f"Unique genome-gene combinations: {len(gene_records):,}")
print(f"Unique AMR-associated genes: {gene_records['Element symbol'].nunique()}")

# ============================================================
# PANEL A: TOP 20 AMR-ASSOCIATED GENES
# ============================================================

gene_counts = (
    gene_records.groupby("Element symbol")["accession"]
    .nunique()
    .sort_values(ascending=False)
)

gene_prev = gene_counts.rename("genomes").reset_index()
gene_prev["percent"] = gene_prev["genomes"] / n_genomes * 100

top20 = gene_prev.head(20).sort_values("percent")

top20.to_csv(
    DATA_DIR / "figure2_final_panelA_top20_genes.csv",
    index=False
)

# ============================================================
# PANEL B: AMR CLASS PREVALENCE
# ============================================================

# Split slash-delimited AMRFinder class labels for exploratory
# individual class summaries. A genome can occur in multiple classes.
class_records = gene_records[["accession", "Element symbol", "Class"]].copy()

class_records["normalized_class"] = (
    class_records["Class"].str.split("/")
)

class_records = class_records.explode("normalized_class")
class_records["normalized_class"] = (
    class_records["normalized_class"].str.strip()
)

class_prev = (
    class_records.drop_duplicates(["accession", "normalized_class"])
    .groupby("normalized_class")["accession"]
    .nunique()
    .sort_values(ascending=True)
    .rename("genomes")
    .reset_index()
)

class_prev["percent"] = class_prev["genomes"] / n_genomes * 100

class_prev.to_csv(
    DATA_DIR / "figure2_final_panelB_class_prevalence.csv",
    index=False
)

# ============================================================
# PANEL C: CLUSTERED AMR GENE PRESENCE/ABSENCE
# ============================================================

# Exclude the two nearly universal genes from the heatmap so that
# variable gene profiles are easier to distinguish.
excluded = {"mepA", "tet(38)"}

variable_genes = (
    gene_prev[~gene_prev["Element symbol"].isin(excluded)]
    .sort_values("genomes", ascending=False)
    .head(20)["Element symbol"]
    .tolist()
)

presence = pd.crosstab(
    gene_records["accession"],
    gene_records["Element symbol"]
)

# Ensure all 3,699 genomes are represented
all_accessions = sorted(amr["accession"].unique())
presence = presence.reindex(
    index=all_accessions,
    columns=variable_genes,
    fill_value=0
)

presence = (presence > 0).astype(np.uint8)

# Jaccard clustering across genome profiles
print("\nClustering genomes for Panel C...")
distance = pdist(presence.values, metric="jaccard")

if not np.isfinite(distance).all():
    raise ValueError("Non-finite distances found in heatmap clustering")

tree = linkage(distance, method="average")
order = leaves_list(tree)

clustered = presence.iloc[order]

clustered.to_csv(
    DATA_DIR / "figure2_final_panelC_clustered_presence_absence.csv"
)

pd.DataFrame({
    "cluster_order": np.arange(1, len(order) + 1),
    "accession": clustered.index
}).to_csv(
    DATA_DIR / "figure2_final_panelC_genome_order.csv",
    index=False
)

# ============================================================
# PANEL D: mec PROFILES AND SCCmec CLASSIFICATION
# ============================================================

required_mec = [
    "accession",
    "mecA_detected",
    "mecC_detected",
    "mecC2_detected",
    "sccmec_cge"
]

missing = set(required_mec) - set(mec.columns)

if missing:
    raise ValueError(f"Missing methicillin metadata columns: {missing}")

mec = mec.copy()

# Convert Boolean fields robustly
def to_bool(value):
    if pd.isna(value):
        return False
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    return str(value).strip().lower() in {"true", "1", "yes"}

for col in ["mecA_detected", "mecC_detected", "mecC2_detected"]:
    mec[col] = mec[col].apply(to_bool)

mec["mec_profile"] = mec.apply(
    lambda r: "+".join(
        gene for gene, col in [
            ("mecA", "mecA_detected"),
            ("mecC", "mecC_detected"),
            ("mecC2", "mecC2_detected")
        ] if r[col]
    ) or "None detected",
    axis=1
)

if mec["accession"].nunique() != N_EXPECTED:
    raise ValueError(
        "Methicillin metadata does not contain exactly 3,699 unique genomes"
    )

profile_order = [
    "None detected",
    "mecA",
    "mecC",
    "mecA+mecC2"
]

profile_counts = (
    mec["mec_profile"]
    .value_counts()
    .reindex(profile_order, fill_value=0)
    .rename_axis("profile")
    .reset_index(name="genomes")
)

profile_counts["percent"] = (
    profile_counts["genomes"] / N_EXPECTED * 100
)

profile_counts.to_csv(
    DATA_DIR / "figure2_final_panelD_mec_profiles.csv",
    index=False
)

scc_counts = (
    mec["sccmec_cge"]
    .fillna("Not reported")
    .value_counts()
    .rename_axis("sccmec_type")
    .reset_index(name="genomes")
    .sort_values("genomes", ascending=True)
)

scc_counts.to_csv(
    DATA_DIR / "figure2_final_panelD_sccmec_counts.csv",
    index=False
)

# Cross-tabulation for source data
scc_cross = pd.crosstab(
    mec["sccmec_cge"].fillna("Not reported"),
    mec["mec_profile"]
)

scc_cross.to_csv(
    DATA_DIR / "figure2_final_panelD_sccmec_by_mec_profile.csv"
)

# ============================================================
# CREATE PUBLICATION FIGURE
# ============================================================

fig = plt.figure(figsize=(16, 12))

outer = GridSpec(
    2, 2,
    figure=fig,
    left=0.075,
    right=0.97,
    bottom=0.08,
    top=0.91,
    wspace=0.30,
    hspace=0.36
)

# ------------------------------------------------------------
# PANEL A
# ------------------------------------------------------------

axA = fig.add_subplot(outer[0, 0])

bars = axA.barh(
    top20["Element symbol"],
    top20["percent"],
    height=0.72
)

axA.set_xlabel("Genomes carrying gene (%)")
axA.set_title("A. Most frequently detected AMR-associated genes", loc="left")
axA.set_xlim(0, max(top20["percent"]) * 1.18)
axA.grid(axis="x", alpha=0.22)
axA.set_axisbelow(True)

for bar, count, pct in zip(
    bars, top20["genomes"], top20["percent"]
):
    axA.text(
        bar.get_width() + 0.5,
        bar.get_y() + bar.get_height() / 2,
        f"{count:,} ({pct:.1f}%)",
        va="center",
        fontsize=7.5
    )

# ------------------------------------------------------------
# PANEL B
# ------------------------------------------------------------

axB = fig.add_subplot(outer[0, 1])

bars = axB.barh(
    class_prev["normalized_class"],
    class_prev["percent"],
    height=0.72
)

axB.set_xlabel("Genomes with class-associated annotation (%)")
axB.set_title("B. AMRFinderPlus resistance-class annotations", loc="left")
axB.set_xlim(0, max(class_prev["percent"]) * 1.18)
axB.grid(axis="x", alpha=0.22)
axB.set_axisbelow(True)

for bar, count, pct in zip(
    bars, class_prev["genomes"], class_prev["percent"]
):
    axB.text(
        bar.get_width() + 0.5,
        bar.get_y() + bar.get_height() / 2,
        f"{count:,} ({pct:.1f}%)",
        va="center",
        fontsize=7.5
    )

# ------------------------------------------------------------
# PANEL C
# ------------------------------------------------------------

axC = fig.add_subplot(outer[1, 0])

heat = axC.imshow(
    clustered.values,
    aspect="auto",
    interpolation="nearest",
    cmap="Greys",
    vmin=0,
    vmax=1
)

axC.set_title(
    "C. Clustered AMR-associated gene profiles",
    loc="left"
)

axC.set_xlabel("AMR-associated genes")
axC.set_ylabel("Genomes (n = 3,699)")

axC.set_xticks(np.arange(len(variable_genes)))
axC.set_xticklabels(
    variable_genes,
    rotation=65,
    ha="right",
    fontsize=7
)

axC.set_yticks([])

# ------------------------------------------------------------
# PANEL D: TWO SUBPANELS
# ------------------------------------------------------------

inner = GridSpecFromSubplotSpec(
    1, 2,
    subplot_spec=outer[1, 1],
    width_ratios=[0.85, 1.5],
    wspace=0.48
)

axD1 = fig.add_subplot(inner[0, 0])
axD2 = fig.add_subplot(inner[0, 1])

# mec-family profiles
profile_plot = profile_counts.sort_values("genomes", ascending=True)

bars = axD1.barh(
    profile_plot["profile"],
    profile_plot["percent"],
    height=0.65
)

axD1.set_title("mec-family profiles", loc="left", fontsize=10)
axD1.set_xlabel("Genomes (%)")
axD1.grid(axis="x", alpha=0.2)
axD1.set_axisbelow(True)
axD1.set_xlim(0, 65)

for bar, count, pct in zip(
    bars,
    profile_plot["genomes"],
    profile_plot["percent"]
):
    axD1.text(
        bar.get_width() + 0.6,
        bar.get_y() + bar.get_height() / 2,
        f"{count:,}",
        va="center",
        fontsize=7
    )

# SCCmec distribution
scc_plot = scc_counts.copy()

bars = axD2.barh(
    scc_plot["sccmec_type"],
    scc_plot["genomes"],
    height=0.72
)

axD2.set_title("SCCmec classification", loc="left", fontsize=10)
axD2.set_xlabel("Number of genomes")
axD2.grid(axis="x", alpha=0.2)
axD2.set_axisbelow(True)

for bar, count in zip(bars, scc_plot["genomes"]):
    axD2.text(
        bar.get_width() + 5,
        bar.get_y() + bar.get_height() / 2,
        f"{count:,}",
        va="center",
        fontsize=7
    )

axD2.set_xlim(0, max(scc_plot["genomes"]) * 1.28)

# Shared panel D title
axD1.text(
    -0.02, 1.12,
    "D. Methicillin-resistance determinants and SCCmec classification",
    transform=axD1.transAxes,
    fontsize=12,
    fontweight="bold",
    ha="left"
)

# ============================================================
# FIGURE TITLE AND FOOTNOTE
# ============================================================

fig.suptitle(
    "Antimicrobial-resistance-associated genomic landscape of "
    "3,699 Staphylococcus aureus genomes",
    fontsize=16,
    fontweight="bold",
    y=0.965
)

footnote = (
    "AMR-associated genes were counted once per genome. "
    "Panel B expands slash-delimited AMRFinderPlus class labels; "
    "genomes may occur in multiple classes. "
    "Panel C excludes the nearly universal mepA and tet(38) annotations. "
    "Gene detection does not establish phenotypic antimicrobial resistance. "
    "SCCmec classification and mec-family gene detection are reported separately."
)

fig.text(
    0.075, 0.025,
    footnote,
    ha="left",
    va="bottom",
    fontsize=8,
    wrap=True
)

# ============================================================
# EXPORT
# ============================================================

png = MAIN_DIR / f"{PREFIX}.png"
pdf = PDF_DIR / f"{PREFIX}.pdf"
svg = SVG_DIR / f"{PREFIX}.svg"

fig.savefig(png, dpi=600, bbox_inches="tight")
fig.savefig(pdf, bbox_inches="tight")
fig.savefig(svg, bbox_inches="tight")

plt.close(fig)

print("\n" + "=" * 70)
print("FIGURE 2 GENERATED SUCCESSFULLY")
print("=" * 70)

print("PNG:", png)
print("PDF:", pdf)
print("SVG:", svg)

print("\nSource-data files:")
for f in sorted(DATA_DIR.glob("figure2_final_*.csv")):
    print(" -", f.name)

print("\nFinal validation:")
print("Genomes:", n_genomes)
print("AMR genes:", gene_records["Element symbol"].nunique())
print("Heatmap genes:", len(variable_genes))
print("mec-positive genomes:", int(mec["mec_profile"].ne("None detected").sum()))
print("SCCmec categories:", mec["sccmec_cge"].nunique())

