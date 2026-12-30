#!/usr/bin/env python3
"""Figure 2 v3 — lineage-adjusted metabolic repertoire divergence."""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch, PathPatch
from matplotlib.path import Path as MPath
from matplotlib.colors import TwoSlopeNorm

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
SRC = ROOT / "figures" / "source_data"
MAIN = ROOT / "figures" / "main"
PDF = ROOT / "figures" / "pdf"
SVG = ROOT / "figures" / "svg"

COL_MRSA = "#B2182B"
COL_MSSA = "#2166AC"
COL_NS = "#BDBDBD"
COL_NOT = "#7A7A7A"
BOX_MRSA = "#D58A94"
BOX_MSSA = "#9BB8D7"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "axes.labelsize": 9.7,
    "axes.titlesize": 10.8,
    "axes.titleweight": "bold",
    "xtick.labelsize": 8.4,
    "ytick.labelsize": 8.4,
    "legend.fontsize": 8.5,
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 300,
    "figure.dpi": 150,
})

a = pd.read_csv(SRC / "figure2_panelA_cc_adjusted.csv")
b = pd.read_csv(SRC / "figure2_panelB_functional_classes.csv")
be = pd.read_csv(SRC / "figure2_panelB_enrichment.csv")
cc = pd.read_csv(SRC / "figure2_panelC_within_cc.csv")
cc_counts = pd.read_csv(SRC / "figure2_panelC_cc_counts.csv")
fdf = pd.read_csv(SRC / "figure2_panelEF_network_growth.csv")


def clean(s, n=36):
    s = str(s)
    return s if len(s) <= n else s[:n - 1] + "…"


def add_panel_label(ax, letter, title, dx=-0.08, dy=1.04):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=12, fontweight="bold",
            va="bottom", ha="right")
    ax.set_title(title, loc="left", fontsize=10.5, fontweight="bold", pad=8)


fig = plt.figure(figsize=(14, 16.5))
outer = GridSpec(3, 1, figure=fig, left=0.075, right=0.985, top=0.91, bottom=0.05,
                 hspace=0.31, height_ratios=[1.0, 1.18, 1.10])
row1 = outer[0].subgridspec(1, 2, width_ratios=[1.0, 1.35], wspace=0.48)
row2 = outer[1].subgridspec(1, 2, width_ratios=[0.60, 0.40], wspace=0.17)
row3 = outer[2].subgridspec(1, 2, width_ratios=[0.40, 0.60], wspace=0.17)

# ---------------------------------------------------------------------------
# A — CC-adjusted reaction divergence (summary counts live in the legend/subtitle)
# ---------------------------------------------------------------------------
axA = fig.add_subplot(row1[0, 0])
add_panel_label(axA, "A", "Reaction divergence after CC adjustment")
test = a[a.MH_p_adjusted.notna()].copy()
test["log2_or"] = test.log2_or.fillna(pd.Series(np.where(test.MH_odds_ratio == 0, -5, 5), index=test.index))
test["neglog"] = -np.log10(test.MH_p_adjusted.clip(lower=1e-300))
test["category"] = np.where(test.MH_p_adjusted >= 0.05, "Not significant",
                            np.where(test.MH_odds_ratio > 1, "MRSA-enriched", "MSSA-enriched"))
for cat, color, alpha, z in [("Not significant", COL_NS, 0.55, 1),
                             ("MSSA-enriched", COL_MSSA, 0.8, 2),
                             ("MRSA-enriched", COL_MRSA, 0.8, 3)]:
    s = test[test.category == cat]
    axA.scatter(s.log2_or, np.minimum(s.neglog, 20), s=9, color=color, alpha=alpha,
                edgecolors="none", zorder=z)
axA.axhline(-np.log10(0.05), color="#777777", lw=0.8, ls="--")
axA.axvline(0, color="#777777", lw=0.8, ls="--")
axA.set_xlim(-5.3, 5.3)
axA.set_ylim(0, 21)
axA.set_xlabel("log2 Mantel–Haenszel OR (MRSA vs MSSA)")
axA.set_ylabel("−log10 FDR-adjusted P")
from matplotlib.lines import Line2D
leg_handles = [
    Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_MRSA, markersize=5.5, label="MRSA-enriched (n=125)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_MSSA, markersize=5.5, label="MSSA-enriched (n=361)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_NS, markersize=5.5, label="Not significant (n=1,207)"),
    Line2D([0], [0], color="#777777", lw=0.9, ls="--", label="BH FDR = 0.05"),
]
axA.legend(handles=leg_handles, loc="upper left", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=7.5, borderpad=0.4, labelspacing=0.28, handletextpad=0.5)

# ---------------------------------------------------------------------------
# B — functional classes and enrichment vs the tested background
# ---------------------------------------------------------------------------
b = b.merge(be[["category", "n_tested", "proportion_significant", "prop_ci_low",
                "prop_ci_high", "fisher_or", "fisher_p", "fisher_p_adjusted"]],
            on="category", how="left")
bgrid = row1[0, 1].subgridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.18)
axB = fig.add_subplot(bgrid[0, 0])
axB2 = fig.add_subplot(bgrid[0, 1], sharey=axB)
axB.text(-0.02, 1.04, "B", transform=axB.transAxes, fontsize=12, fontweight="bold",
         va="bottom", ha="right")
axB.set_title("  Functional classes of CC-adjusted reactions", loc="left", fontsize=10.5,
              fontweight="bold", pad=8)
bb = b.iloc[::-1].reset_index(drop=True)
yy = np.arange(len(bb))
axB.barh(yy, bb.MRSA, color=COL_MRSA, height=0.60, label="MRSA")
axB.barh(yy, bb.MSSA, left=bb.MRSA, color=COL_MSSA, height=0.60, label="MSSA")
labels = [f"{cat}{' *' if q < 0.05 else ''}" for cat, q in zip(bb.category, bb.fisher_p_adjusted)]
axB.set_yticks(yy)
axB.set_yticklabels(labels, fontsize=8.0)
axB.set_xlabel("Significant reactions")
axB.legend(loc="lower right", frameon=False, ncol=2, fontsize=8.0)
for i, r in bb.iterrows():
    axB.text(r.total + 2, i, str(int(r.total)), va="center", ha="left", fontsize=7.0, color="#333333")
axB.set_xlim(0, max(bb.total) + 26)
axB2.errorbar(bb.proportion_significant * 100, yy,
              xerr=[ (bb.proportion_significant - bb.prop_ci_low) * 100,
                     (bb.prop_ci_high - bb.proportion_significant) * 100 ],
              fmt="o", color="#444444", ecolor="#888888", ms=4, capsize=2, lw=1.0, zorder=3)
axB2.axvline(486 / 1693 * 100, color="#777777", lw=0.9, ls="--")
axB2.set_xlabel("Significant (% of tested)")
axB2.set_xlim(0, 100)
axB2.set_title("Proportion significant\n(tested background)", fontsize=8.8, fontweight="bold", pad=4)
axB2.tick_params(labelleft=False)
axB2.text(486 / 1693 * 100 + 1.5, len(bb) - 0.6, "28.7%", fontsize=7.0, color="#777777", va="top")
axB2.text(0.98, 0.02, "BH FDR * <0.05", transform=axB2.transAxes, ha="right", va="bottom",
          fontsize=7.0, color="#555555")

# ---------------------------------------------------------------------------
# C — within-CC MRSA-MSSA differences, with a visual gap before "All"
# ---------------------------------------------------------------------------
axC = fig.add_subplot(row2[0, 0])
add_panel_label(axC, "C", "Within-CC MRSA−MSSA differences")
ccs = list(cc_counts.cc)
labels = [f"{r.cc}\n{r.MRSA}/{r.MSSA}" for _, r in cc_counts.iterrows()] + ["", "Unadjusted\n1,699/2,000"]
mat = cc[ccs + ["All"]].values
mat = np.insert(mat, len(ccs), np.nan, axis=1)
norm = TwoSlopeNorm(vmin=-60, vcenter=0, vmax=60)
im = axC.imshow(mat, aspect="auto", cmap="RdBu_r", norm=norm)
im.cmap.set_bad("white")
axC.set_yticks(np.arange(len(cc)))
axC.set_yticklabels([clean(x, 36) for x in cc.short_name], fontsize=8.1)
axC.set_xticks(np.arange(len(labels)))
axC.set_xticklabels(labels, rotation=0, ha="center", fontsize=6.6)
axC.axhline(9.5, color="black", lw=0.8)
axC.set_xlabel("Clonal complex (MRSA/MSSA counts)")
cbar = fig.colorbar(im, ax=axC, fraction=0.045, pad=0.03)
cbar.set_label("MRSA − MSSA prevalence (percentage points)", fontsize=8.0)
cbar.ax.tick_params(labelsize=7.0)

# ---------------------------------------------------------------------------
# D — repertoire size (effect sizes are in the legend)
# ---------------------------------------------------------------------------
axD = fig.add_subplot(row2[0, 1])
add_panel_label(axD, "D", "Reaction repertoire size")
data = [fdf.loc[fdf.group == "MRSA", "n_reactions"].dropna().values,
        fdf.loc[fdf.group == "MSSA", "n_reactions"].dropna().values]
bp = axD.boxplot(data, patch_artist=True, widths=0.50, showfliers=False,
                 medianprops=dict(color="black", lw=1.0),
                 boxprops=dict(lw=0.7), whiskerprops=dict(lw=0.7), capprops=dict(lw=0.7))
for patch, color in zip(bp["boxes"], [BOX_MRSA, BOX_MSSA]):
    patch.set_facecolor(color)
axD.set_xticklabels(["MRSA\n(n=1,699)", "MSSA\n(n=2,000)"])
axD.set_ylabel("Reactions per model")
axD.set_xlim(0.55, 2.45)

# ---------------------------------------------------------------------------
# E — predicted growth (effect sizes are in the legend)
# ---------------------------------------------------------------------------
axE = fig.add_subplot(row3[0, 0])
add_panel_label(axE, "E", "Predicted growth capacity (in silico)")
positions = [0.85, 1.15, 2.45, 2.75]
colors = [BOX_MRSA, BOX_MSSA, BOX_MRSA, BOX_MSSA]
box_data = [fdf.loc[fdf.group == "MRSA", "growth"], fdf.loc[fdf.group == "MSSA", "growth"],
            fdf.loc[fdf.group == "MRSA", "growth_lactate"], fdf.loc[fdf.group == "MSSA", "growth_lactate"]]
bp2 = axE.boxplot(box_data, positions=positions, patch_artist=True, widths=0.25,
                  showfliers=False, medianprops=dict(color="black", lw=0.8),
                  boxprops=dict(lw=0.6), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
for patch, color in zip(bp2["boxes"], colors):
    patch.set_facecolor(color)
axE.set_xticks([1.0, 2.6]); axE.set_xticklabels(["Glucose", "Lactate"])
axE.set_ylabel("Predicted biomass flux (model units)")
axE.set_xlim(0.45, 3.15)
legend_handles = [
    Patch(facecolor=BOX_MRSA, edgecolor="#4A4A4A", linewidth=0.8, label="MRSA (n=1,699)"),
    Patch(facecolor=BOX_MSSA, edgecolor="#4A4A4A", linewidth=0.8, label="MSSA (n=2,000)")
]
axE.legend(handles=legend_handles, loc="upper right", frameon=True,
           facecolor="white", edgecolor="none", fontsize=8)

# ---------------------------------------------------------------------------
# F — alluvial summary with transition counts on the ribbons
# ---------------------------------------------------------------------------
axF = fig.add_subplot(row3[0, 1])
add_panel_label(axF, "F", "Lineage adjustment reshapes the reaction signal")
axF.set_xlim(0, 1); axF.set_ylim(0, 1); axF.axis("off")
left = [("Unadjusted\nsignificant", 649, COL_MRSA),
        ("Unadjusted\nnot significant", 1761, COL_NS)]
right = [("CC-adjusted\nsignificant", 486, COL_MRSA),
         ("CC-adjusted\nnot significant", 1207, COL_NS),
         ("Not tested\nwithin CC", 717, COL_NOT)]
flows = [("Unadjusted\nsignificant", "CC-adjusted\nsignificant", 426, COL_MRSA),
         ("Unadjusted\nsignificant", "CC-adjusted\nnot significant", 220, "#C9C9C9"),
         ("Unadjusted\nsignificant", "Not tested\nwithin CC", 3, "#A8A8A8"),
         ("Unadjusted\nnot significant", "CC-adjusted\nsignificant", 60, "#D9A0A2"),
         ("Unadjusted\nnot significant", "CC-adjusted\nnot significant", 987, "#D9D9D9"),
         ("Unadjusted\nnot significant", "Not tested\nwithin CC", 714, "#BDBDBD")]
xL, xR = 0.20, 0.80
L = {}
y = 0.88
for name, n, color in left:
    h = 0.78 * n / 2410
    L[name] = (y - h, y, h, color); y -= h + 0.02
R = {}
y = 0.88
for name, n, color in right:
    h = 0.78 * n / 2410
    R[name] = (y - h, y, h, color); y -= h + 0.02
for name, n, color in left:
    y0, y1, h, c = L[name]
    axF.add_patch(plt.Rectangle((xL - 0.06, y0), 0.06, h, color=c, lw=0.5, ec="white"))
    axF.text(xL - 0.075, (y0 + y1) / 2, f"{name}\n(n={n:,})", ha="right", va="center", fontsize=8.0, color="#333333")
for name, n, color in right:
    y0, y1, h, c = R[name]
    axF.add_patch(plt.Rectangle((xR, y0), 0.06, h, color=c, lw=0.5, ec="white"))
    axF.text(xR + 0.075, (y0 + y1) / 2, f"{name}\n(n={n:,})", ha="left", va="center", fontsize=8.0, color="#333333")
for src, dst, n, color in flows:
    if n == 0:
        continue
    y0s, y1s, hs, cs = L[src]
    total_src = 649 if src == left[0][0] else 1761
    prev = sum(f[2] for f in flows if f[0] == src and flows.index(f) < flows.index((src, dst, n, color)))
    fs = y0s + hs * prev / total_src
    fe = fs + hs * n / total_src
    y0d, y1d, hd, cd = R[dst]
    total_dst = {"CC-adjusted\nsignificant": 486, "CC-adjusted\nnot significant": 1207, "Not tested\nwithin CC": 717}[dst]
    prev_d = sum(f[2] for f in flows if f[1] == dst and flows.index(f) < flows.index((src, dst, n, color)))
    ds = y1d - hd * prev_d / total_dst
    de = ds - hd * n / total_dst
    verts = [(xL, fs), (xL + 0.22, fs), (xR - 0.22, ds), (xR, ds),
             (xR, de), (xR - 0.22, de), (xL + 0.22, fe), (xL, fe), (xL, fs)]
    codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4,
             MPath.LINETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CLOSEPOLY]
    axF.add_patch(PathPatch(MPath(verts, codes), facecolor=color, alpha=0.65, lw=0))
    axF.text(0.71, (ds + de) / 2, str(n), ha="center", va="center", fontsize=7.2, color="#222222",
             bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85), zorder=5)
axF.text(0.5, 0.02, "717 reactions had no within-CC variation and could not be tested; they are lineage-fixed and cannot be assigned as resistance effects in this design.",
         ha="center", va="bottom", fontsize=7.4, color="#555555")

fig.suptitle("Figure 2. Lineage-adjusted metabolic repertoire divergence in genomically classified MRSA and MSSA",
             fontsize=13.5, fontweight="bold", y=0.985)
fig.text(0.5, 0.955,
         "3,699 genomes  |  2,410 filtered reactions  |  unadjusted 177 / 472  |  CC-adjusted 125 / 361 (486) among 1,693 testable  |  717 not tested",
         ha="center", va="top", fontsize=9.2, color="#555555")

out_png = MAIN / "Figure2_metabolic_divergence.png"
out_pdf = PDF / "Figure2_metabolic_divergence.pdf"
out_svg = SVG / "Figure2_metabolic_divergence.svg"
fig.savefig(out_png, bbox_inches="tight", facecolor="white")
fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
fig.savefig(out_svg, bbox_inches="tight", facecolor="white")
print("saved", out_png)
print("saved", out_pdf)
print("saved", out_svg)
