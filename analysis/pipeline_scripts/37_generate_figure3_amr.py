from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.spatial.distance import pdist
from scipy.cluster.hierarchy import linkage, leaves_list

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"

AMR_FILE = ROOT / "figures/source_data/figure2_v2_amr_records.csv"
MEC_FILE = ROOT / "figures/source_data/figure2_methicillin_determinant_metadata.csv"

DATA = ROOT / "figures/source_data"
MAIN = ROOT / "figures/main"
PDF = ROOT / "figures/pdf"
SVG = ROOT / "figures/svg"

for folder in [DATA, MAIN, PDF, SVG]:
    folder.mkdir(parents=True, exist_ok=True)

PREFIX = "Figure3_amr_sccmec_landscape"
N = 3699

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})

# ------------------------------------------------------------
# LOAD DATA
# ------------------------------------------------------------

amr = pd.read_csv(AMR_FILE)
mec = pd.read_csv(MEC_FILE)

amr = amr.dropna(
    subset=["genome", "Element symbol", "Class"]
).copy()

amr["accession"] = amr["genome"].str.replace(
    "_genomic", "", regex=False
)

if amr["accession"].nunique() != N:
    raise ValueError("AMRFinder dataset does not contain 3,699 genomes.")

genes = amr.drop_duplicates(
    ["accession", "Element symbol"]
).copy()

# ------------------------------------------------------------
# PANEL A: GENE PREVALENCE
# ------------------------------------------------------------

gene_prev = (
    genes.groupby("Element symbol")["accession"]
    .nunique()
    .rename("genomes")
    .reset_index()
)

gene_prev["percent"] = gene_prev["genomes"] / N * 100

top20 = gene_prev.nlargest(
    20, "genomes"
).sort_values("percent")

top20.to_csv(
    DATA / "figure3_amr_panelA_gene_prevalence.csv",
    index=False
)

# ------------------------------------------------------------
# PANEL B: CLASS PREVALENCE
# ------------------------------------------------------------

class_data = genes[["accession", "Class"]].copy()

class_data["class"] = class_data["Class"].str.split("/")
class_data = class_data.explode("class")
class_data["class"] = class_data["class"].str.strip()

class_prev = (
    class_data.drop_duplicates(["accession", "class"])
    .groupby("class")["accession"]
    .nunique()
    .rename("genomes")
    .reset_index()
)

class_prev["percent"] = class_prev["genomes"] / N * 100
class_prev = class_prev.sort_values("percent")

class_prev.to_csv(
    DATA / "figure3_amr_panelB_class_prevalence.csv",
    index=False
)

# ------------------------------------------------------------
# PANEL C: CLUSTERED HEATMAP
# ------------------------------------------------------------

variable_genes = (
    gene_prev[~gene_prev["Element symbol"].isin(["mepA", "tet(38)"])]
    .nlargest(20, "genomes")["Element symbol"]
    .tolist()
)

presence = pd.crosstab(
    genes["accession"],
    genes["Element symbol"]
)

accessions = sorted(amr["accession"].unique())

presence = presence.reindex(
    index=accessions,
    columns=variable_genes,
    fill_value=0
)

presence = (presence > 0).astype(np.uint8)

print("Clustering 3,699 genomes...")
distance = pdist(presence.values, metric="jaccard")
tree = linkage(distance, method="average")
order = leaves_list(tree)

clustered = presence.iloc[order]

clustered.to_csv(
    DATA / "figure3_amr_panelC_heatmap.csv"
)

# ------------------------------------------------------------
# PANEL D: mec AND SCCmec
# ------------------------------------------------------------

def to_bool(x):
    if pd.isna(x):
        return False
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    return str(x).strip().lower() in {"true", "1", "yes"}

for col in ["mecA_detected", "mecC_detected", "mecC2_detected"]:
    mec[col] = mec[col].apply(to_bool)

if mec["accession"].nunique() != N:
    raise ValueError("Methicillin metadata does not contain 3,699 genomes.")

mec["profile"] = mec.apply(
    lambda r: "+".join(
        gene for gene, col in [
            ("mecA", "mecA_detected"),
            ("mecC", "mecC_detected"),
            ("mecC2", "mecC2_detected")
        ] if r[col]
    ) or "None detected",
    axis=1
)

profile_order = [
    "None detected", "mecA", "mecC", "mecA+mecC2"
]

profile = (
    mec["profile"].value_counts()
    .reindex(profile_order, fill_value=0)
    .rename_axis("profile")
    .reset_index(name="genomes")
)

profile["percent"] = profile["genomes"] / N * 100
profile["display"] = profile["profile"].map({
    "None detected": "Neither detected",
    "mecA": "mecA-only",
    "mecC": "mecC-only",
    "mecA+mecC2": "mecA+mecC2",
}).fillna(profile["profile"])

profile.to_csv(
    DATA / "figure3_amr_panelD_mec_profiles.csv",
    index=False
)

scc = (
    mec["sccmec_cge"].fillna("Not reported")
    .value_counts()
    .rename_axis("full_type")
    .reset_index(name="genomes")
)

# Short labels for visual display only
short_labels = {
    "Not Assigned": "Not assigned",
    "SCCmec_type_I(1B)": "I (1B)",
    "SCCmec_type_II(2A)": "II (2A)",
    "SCCmec_type_III(3A)": "III (3A)",
    "SCCmec_type_IV(2B)": "IV (2B)",
    "SCCmec_type_IV(2B&5)": "IV (2B&5)",
    "SCCmec_type_V(5C2)": "V (5C2)",
    "SCCmec_type_V(5C2&5)": "V (5C2&5)",
    "SCCmec_type_VI(4B)": "VI (4B)",
    "SCCmec_type_VII(5C1)": "VII (5C1)",
    "SCCmec_type_VIII(4A)": "VIII (4A)",
    "SCCmec_type_IX(1C2)": "IX (1C2)",
    "SCCmec_type_XI(8E)": "XI (8E)",
    "SCCmec_type_XII(9C2)": "XII (9C2)",
    "SCCmec_type_XIII(9A)": "XIII (9A)",
}

scc["label"] = scc["full_type"].map(short_labels).fillna(scc["full_type"])
scc = scc.sort_values("genomes")

scc.to_csv(
    DATA / "figure3_amr_panelD_sccmec_counts.csv",
    index=False
)

pd.crosstab(mec["sccmec_cge"], mec["profile"]).to_csv(
    DATA / "figure3_amr_panelD_sccmec_profile_crosscheck.csv"
)

# ------------------------------------------------------------
# FIGURE LAYOUT
# ------------------------------------------------------------

fig = plt.figure(figsize=(18, 16))

gs = fig.add_gridspec(
    3, 2,
    height_ratios=[1.05, 1.35, 1.05],
    width_ratios=[1, 1],
    left=0.085,
    right=0.975,
    top=0.93,
    bottom=0.085,
    hspace=0.58,
    wspace=0.34
)

# ------------------------------------------------------------
# A
# ------------------------------------------------------------

axA = fig.add_subplot(gs[0, 0])

bars = axA.barh(
    top20["Element symbol"],
    top20["percent"],
    height=0.68
)

axA.set_title(
    "A. Most frequently detected AMR-associated genes",
    loc="left"
)
axA.set_xlabel("Genomes carrying gene (%)")
axA.set_xlim(0, 120)
axA.grid(axis="x", alpha=0.2)
axA.set_axisbelow(True)

for bar, count, pct in zip(
    bars, top20["genomes"], top20["percent"]
):
    axA.text(
        bar.get_width() + 1,
        bar.get_y() + bar.get_height()/2,
        f"{count:,} ({pct:.1f}%)",
        va="center",
        fontsize=8
    )

# ------------------------------------------------------------
# B
# ------------------------------------------------------------

axB = fig.add_subplot(gs[0, 1])

bars = axB.barh(
    class_prev["class"],
    class_prev["percent"],
    height=0.68
)

axB.set_title(
    "B. AMRFinderPlus resistance-class annotations",
    loc="left"
)
axB.set_xlabel("Genomes with class-associated annotation (%)")
axB.set_xlim(0, 120)
axB.grid(axis="x", alpha=0.2)
axB.set_axisbelow(True)

for bar, count, pct in zip(
    bars, class_prev["genomes"], class_prev["percent"]
):
    axB.text(
        bar.get_width() + 1,
        bar.get_y() + bar.get_height()/2,
        f"{count:,} ({pct:.1f}%)",
        va="center",
        fontsize=8
    )

# ------------------------------------------------------------
# C: FULL-WIDTH HEATMAP
# ------------------------------------------------------------

axC = fig.add_subplot(gs[1, :])

axC.imshow(
    clustered.values,
    aspect="auto",
    interpolation="nearest",
    cmap="Blues",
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
    rotation=45,
    ha="right",
    fontsize=8
)

axC.set_yticks([])

# ------------------------------------------------------------
# D: mec PROFILES
# ------------------------------------------------------------

axD1 = fig.add_subplot(gs[2, 0])
axD2 = fig.add_subplot(gs[2, 1])

plot_profile = profile.sort_values("genomes")

bars = axD1.barh(
    plot_profile["display"],
    plot_profile["percent"],
    height=0.62
)

axD1.set_title(
    "D. Methicillin-resistance determinant profiles",
    loc="left"
)
axD1.set_xlabel("Genomes (%)")
axD1.set_xlim(0, 75)
axD1.grid(axis="x", alpha=0.2)
axD1.set_axisbelow(True)

for bar, count, pct in zip(
    bars,
    plot_profile["genomes"],
    plot_profile["percent"]
):
    axD1.text(
        bar.get_width() + 1,
        bar.get_y() + bar.get_height()/2,
        f"{count:,} ({pct:.2f}%)",
        va="center",
        fontsize=9
    )

# ------------------------------------------------------------
# D: SCCmec CLASSIFICATION
# ------------------------------------------------------------

bars = axD2.barh(
    scc["label"],
    scc["genomes"],
    height=0.65
)

axD2.set_title(
    "SCCmec classification",
    loc="left"
)
axD2.set_xlabel("Number of genomes")
axD2.grid(axis="x", alpha=0.2)
axD2.set_axisbelow(True)
axD2.set_xlim(0, scc["genomes"].max() * 1.25)

for bar, count in zip(bars, scc["genomes"]):
    axD2.text(
        bar.get_width() + 8,
        bar.get_y() + bar.get_height()/2,
        f"{count:,}",
        va="center",
        fontsize=8
    )

# ------------------------------------------------------------
# TITLE AND FOOTNOTE
# ------------------------------------------------------------

fig.suptitle(
    "Antimicrobial resistance and SCCmec architecture in "
    "3,699 Staphylococcus aureus genomes",
    fontsize=17,
    fontweight="bold",
    y=0.975
)

footnote = (
    "AMR-associated genes were counted once per genome. "
    "Panel B separates slash-delimited AMRFinderPlus class labels; "
    "categories are non-exclusive. Panel C excludes mepA and tet(38) "
    "to emphasize variable gene profiles. Panel D profiles are mutually "
    "exclusive (Neither detected 2,000; mecA-only 1,689; mecC-only 9; "
    "mecA+mecC2 1); Panel A mecA (1,690) includes the one mecA+mecC2 genome. "
    "Gene detection does not establish phenotypic resistance. SCCmec "
    "classification and mec-family gene detection are reported separately."
)

fig.text(
    0.085, 0.035,
    footnote,
    ha="left",
    va="bottom",
    fontsize=8.5,
    wrap=True
)

# ------------------------------------------------------------
# EXPORT
# ------------------------------------------------------------

outputs = {
    "PNG": MAIN / f"{PREFIX}.png",
    "PDF": PDF / f"{PREFIX}.pdf",
    "SVG": SVG / f"{PREFIX}.svg",
}

for fmt, path in outputs.items():
    if fmt == "PNG":
        fig.savefig(path, dpi=600, bbox_inches="tight")
    else:
        fig.savefig(path, bbox_inches="tight")
    print(f"{fmt}: {path}")

plt.close(fig)

print("\nFigure generation complete.")
print("Genomes:", N)
print("Unique AMR-associated genes:", genes["Element symbol"].nunique())
print("Heatmap genes:", len(variable_genes))
print("mec-positive genomes:", int(mec["profile"].ne("None detected").sum()))
print("SCCmec-assigned genomes:", int(
    mec["sccmec_cge"].fillna("Not reported").ne("Not Assigned").sum()
))
print("Discordant SCCmec IV isolate remains included.")
