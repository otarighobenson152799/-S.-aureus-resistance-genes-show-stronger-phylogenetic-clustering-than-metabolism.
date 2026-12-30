from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"
DATA = ROOT / "figures/source_data"
MAIN = ROOT / "figures/main"
PDF = ROOT / "figures/pdf"
SVG = ROOT / "figures/svg"

for folder in [DATA, MAIN, PDF, SVG]:
    folder.mkdir(parents=True, exist_ok=True)

N = 3699
PREFIX = "Figure3_population_structure_final"

# ------------------------------------------------------------
# LOAD CLEAN DATA
# ------------------------------------------------------------

cc = pd.read_csv(DATA / "figure3_mlst_cc_clean_counts.csv")
st = pd.read_csv(DATA / "figure3_mlst_st_clean_counts.csv", dtype={"type": str})
spa = pd.read_csv(DATA / "figure3_spa_type_clean_counts.csv", dtype={"type": str})
coverage = pd.read_csv(DATA / "figure3_typing_coverage.csv")

# Validate source counts
for name, table in [("CC", cc), ("ST", st), ("spa", spa)]:
    if table["genomes"].sum() > N:
        raise ValueError(f"{name} counts exceed the total collection.")

# Top categories
cc_top = cc.nlargest(15, "genomes").sort_values("genomes")
st_top = st.nlargest(20, "genomes").sort_values("genomes")
spa_top = spa.nlargest(20, "genomes").sort_values("genomes")

# Use percentage of all 3,699 genomes consistently
for table in [cc_top, st_top, spa_top]:
    table["percent_all_genomes"] = table["genomes"] / N * 100

cc_top.to_csv(DATA / "figure3_final_panelA_top15_CC.csv", index=False)
st_top.to_csv(DATA / "figure3_final_panelB_top20_ST.csv", index=False)
spa_top.to_csv(DATA / "figure3_final_panelC_top20_spa.csv", index=False)

# ------------------------------------------------------------
# FIGURE STYLE
# ------------------------------------------------------------

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})

fig = plt.figure(figsize=(18, 14))

gs = fig.add_gridspec(
    2, 2,
    left=0.10,
    right=0.97,
    top=0.91,
    bottom=0.12,
    wspace=0.34,
    hspace=0.40
)

# ------------------------------------------------------------
# PANEL A: CLONAL COMPLEX
# ------------------------------------------------------------

axA = fig.add_subplot(gs[0, 0])

bars = axA.barh(
    cc_top["type"],
    cc_top["percent_all_genomes"],
    height=0.70
)

axA.set_title("A. Clonal-complex distribution", loc="left")
axA.set_xlabel("All genomes (%)")
axA.set_ylabel("Clonal complex")
axA.grid(axis="x", alpha=0.22)
axA.set_axisbelow(True)

max_a = cc_top["percent_all_genomes"].max()
axA.set_xlim(0, max_a * 1.30)

for bar, count, pct in zip(
    bars, cc_top["genomes"], cc_top["percent_all_genomes"]
):
    axA.text(
        bar.get_width() + max_a * 0.015,
        bar.get_y() + bar.get_height() / 2,
        f"{count:,} ({pct:.1f}%)",
        va="center",
        fontsize=8
    )

# ------------------------------------------------------------
# PANEL B: MLST SEQUENCE TYPES
# ------------------------------------------------------------

axB = fig.add_subplot(gs[0, 1])

bars = axB.barh(
    st_top["type"],
    st_top["percent_all_genomes"],
    height=0.70
)

axB.set_title("B. MLST sequence-type distribution", loc="left")
axB.set_xlabel("All genomes (%)")
axB.set_ylabel("Sequence type")
axB.grid(axis="x", alpha=0.22)
axB.set_axisbelow(True)

max_b = st_top["percent_all_genomes"].max()
axB.set_xlim(0, max_b * 1.32)

for bar, count, pct in zip(
    bars, st_top["genomes"], st_top["percent_all_genomes"]
):
    axB.text(
        bar.get_width() + max_b * 0.015,
        bar.get_y() + bar.get_height() / 2,
        f"{count:,} ({pct:.1f}%)",
        va="center",
        fontsize=8
    )

# ------------------------------------------------------------
# PANEL C: SPA TYPES
# ------------------------------------------------------------

axC = fig.add_subplot(gs[1, 0])

bars = axC.barh(
    spa_top["type"],
    spa_top["percent_all_genomes"],
    height=0.70
)

axC.set_title("C. spa-type distribution", loc="left")
axC.set_xlabel("All genomes (%)")
axC.set_ylabel("spa type")
axC.grid(axis="x", alpha=0.22)
axC.set_axisbelow(True)

max_c = spa_top["percent_all_genomes"].max()
axC.set_xlim(0, max_c * 1.35)

for bar, count, pct in zip(
    bars, spa_top["genomes"], spa_top["percent_all_genomes"]
):
    axC.text(
        bar.get_width() + max_c * 0.015,
        bar.get_y() + bar.get_height() / 2,
        f"{count:,} ({pct:.1f}%)",
        va="center",
        fontsize=8
    )

# ------------------------------------------------------------
# PANEL D: TYPING COVERAGE
# ------------------------------------------------------------

axD = fig.add_subplot(gs[1, 1])

labels = ["MLST sequence type", "Clonal complex", "spa type"]

assigned = coverage.set_index("typing_method").loc[
    ["mlst_st", "mlst_cc", "spa_type"], "assigned"
].to_numpy()

missing = coverage.set_index("typing_method").loc[
    ["mlst_st", "mlst_cc", "spa_type"], "unassigned"
].to_numpy()

assigned_pct = assigned / N * 100
missing_pct = missing / N * 100

y = np.arange(len(labels))

axD.barh(
    y,
    assigned_pct,
    label="Assigned",
    height=0.55
)

axD.barh(
    y,
    missing_pct,
    left=assigned_pct,
    label="Unassigned",
    height=0.55
)

axD.set_yticks(y)
axD.set_yticklabels(labels)
axD.invert_yaxis()
axD.set_xlim(0, 112)
axD.set_xlabel("Genomes (%)")
axD.set_title("D. Population-typing coverage", loc="left")
axD.grid(axis="x", alpha=0.22)
axD.set_axisbelow(True)
axD.legend(frameon=False, loc="lower right")

for i in range(len(labels)):
    axD.text(
        assigned_pct[i] / 2,
        i,
        f"{assigned[i]:,}\n{assigned_pct[i]:.1f}%",
        ha="center",
        va="center",
        fontsize=8,
        color="white",
        fontweight="bold"
    )
    axD.text(
        assigned_pct[i] + missing_pct[i] / 2,
        i,
        f"{missing[i]:,}",
        ha="center",
        va="center",
        fontsize=8
    )

# ------------------------------------------------------------
# TITLE AND FOOTNOTE
# ------------------------------------------------------------

fig.suptitle(
    "Population structure and molecular typing diversity of "
    "3,699 Staphylococcus aureus genomes",
    fontsize=17,
    fontweight="bold",
    y=0.965
)

footnote = (
    "Percentages in panels A–C are calculated using all 3,699 genomes. "
    "Only the 15 most frequent clonal complexes and 20 most frequent "
    "sequence and spa types are displayed. Unassigned or placeholder "
    "typing results are excluded from frequency rankings and shown "
    "in Panel D. Typing categories are not mutually interchangeable."
)

fig.text(
    0.10, 0.055,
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

print("\n" + "=" * 65)
print("FIGURE 3 GENERATED")
print("=" * 65)
print("Total genomes:", N)
print("Clonal complexes displayed:", len(cc_top))
print("Sequence types displayed:", len(st_top))
print("spa types displayed:", len(spa_top))
print("\nTyping coverage:")
print(coverage.to_string(index=False))
