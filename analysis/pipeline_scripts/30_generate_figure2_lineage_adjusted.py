#!/usr/bin/env python3
"""Figure 2 (v2) — lineage-adjusted metabolic repertoire divergence."""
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

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
SRC = ROOT / "figures" / "source_data"
MAIN = ROOT / "figures" / "main"
PDF = ROOT / "figures" / "pdf"
SVG = ROOT / "figures" / "svg"

COL_MRSA = "#B2182B"
COL_MSSA = "#2166AC"
COL_MRSA_L = "#F4B6B8"
COL_MSSA_L = "#B8D0E8"
COL_NS = "#BDBDBD"
COL_NOT = "#7A7A7A"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.labelsize": 9.0,
    "axes.titlesize": 10.0,
    "axes.titleweight": "bold",
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 8.0,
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
cc = pd.read_csv(SRC / "figure2_panelC_within_cc.csv")
cc_counts = pd.read_csv(SRC / "figure2_panelC_cc_counts.csv")
dstat = pd.read_csv(SRC / "figure2_panelD_repertoire_stats.csv").iloc[0]
estat = pd.read_csv(SRC / "figure2_panelE_growth_stats.csv")
raw = pd.read_csv(SRC / "figure2_panelEF_stats.csv")
fdf = pd.read_csv(SRC / "figure2_panelEF_network_growth.csv")
flow = pd.read_csv(SRC / "figure2_panelF_flow.csv")


def clean(s, n=28):
    s = str(s)
    return s if len(s) <= n else s[:n - 1] + "…"


def panel_text(ax, letter, title, x=-0.02, y=1.06):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=15, fontweight="bold",
            va="bottom", ha="left", color="#111111")
    ax.text(x + 0.055, y - 0.006, title, transform=ax.transAxes, fontsize=10.5,
            fontweight="bold", va="bottom", ha="left", color="#111111")


fig = plt.figure(figsize=(13, 14))
outer = GridSpec(3, 1, figure=fig, left=0.075, right=0.985, top=0.895, bottom=0.055,
                 hspace=0.40, height_ratios=[1, 1, 1])
row1 = outer[0].subgridspec(1, 2, width_ratios=[0.42, 0.58], wspace=0.18)
row2 = outer[1].subgridspec(1, 2, width_ratios=[0.58, 0.42], wspace=0.18)
row3 = outer[2].subgridspec(1, 2, width_ratios=[0.42, 0.58], wspace=0.18)

# ---------------------------------------------------------------------------
# A — CC-adjusted reaction divergence
# ---------------------------------------------------------------------------
axA = fig.add_subplot(row1[0, 0])
panel_text(axA, "A", "Reaction divergence after CC adjustment")
test = a[a.MH_p_adjusted.notna()].copy()
test["log2_or"] = test.log2_or.fillna(pd.Series(np.where(test.MH_odds_ratio == 0, -5, 5), index=test.index))
test["neglog"] = -np.log10(test.MH_p_adjusted.clip(lower=1e-300))
test["category"] = np.where(test.MH_p_adjusted >= 0.05, "Not significant",
                            np.where(test.MH_odds_ratio > 1, "MRSA-enriched", "MSSA-enriched"))
for cat, color, alpha, z in [("Not significant", COL_NS, 0.55, 1),
                             ("MSSA-enriched", COL_MSSA, 0.8, 2),
                             ("MRSA-enriched", COL_MRSA, 0.8, 3)]:
    s = test[test.category == cat]
    axA.scatter(s.log2_or, np.minimum(s.neglog, 20), s=8, color=color, alpha=alpha,
                edgecolors="none", zorder=z)
axA.axhline(-np.log10(0.05), color="#777777", lw=0.8, ls="--")
axA.axvline(0, color="#777777", lw=0.8, ls="--")
axA.set_xlim(-5.3, 5.3)
axA.set_ylim(0, 21)
axA.set_xlabel("log2 Mantel–Haenszel OR (MRSA vs MSSA)")
axA.set_ylabel("−log10 FDR-adjusted P")
axA.text(0.98, 0.96, "1,693 testable\n125 MRSA / 361 MSSA\n717 not tested", transform=axA.transAxes,
         ha="right", va="top", fontsize=7.0, color="#333333",
         bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CCCCCC", alpha=0.9))

# ---------------------------------------------------------------------------
# B — functional classes of the CC-adjusted significant reactions
# ---------------------------------------------------------------------------
axB = fig.add_subplot(row1[0, 1])
panel_text(axB, "B", "Functional classes of CC-adjusted reactions")
bb = b.iloc[::-1].reset_index(drop=True)
yy = np.arange(len(bb))
axB.barh(yy, bb.MRSA, color=COL_MRSA, height=0.68, label="MRSA")
axB.barh(yy, bb.MSSA, left=bb.MRSA, color=COL_MSSA, height=0.68, label="MSSA")
axB.set_yticks(yy)
axB.set_yticklabels([clean(x, 30) for x in bb.category], fontsize=7.9)
axB.set_xlabel("Number of CC-adjusted reactions")
axB.legend(loc="lower right", frameon=False, ncol=2, fontsize=7.5)
for i, r in bb.iterrows():
    axB.text(r.total + 2, i, str(int(r.total)), va="center", ha="left", fontsize=6.8, color="#333333")
axB.set_xlim(0, max(bb.total) + 24)

# ---------------------------------------------------------------------------
# C — within-CC MRSA-MSSA differences
# ---------------------------------------------------------------------------
axC = fig.add_subplot(row2[0, 0])
panel_text(axC, "C", "Within-CC MRSA−MSSA differences")
ccs = list(cc_counts.cc)
cols = ccs + ["All"]
# add counts to labels
labels = [f"{r.cc} ({r.MRSA}/{r.MSSA})" for _, r in cc_counts.iterrows()] + ["All (1,699/2,000)"]
mat = cc[cols].values
norm = TwoSlopeNorm(vmin=-60, vcenter=0, vmax=60)
im = axC.imshow(mat, aspect="auto", cmap="RdBu_r", norm=norm)
axC.set_yticks(np.arange(len(cc)))
axC.set_yticklabels([clean(x, 36) for x in cc.short_name], fontsize=7.6)
axC.set_xticks(np.arange(len(cols)))
axC.set_xticklabels(labels, rotation=45, ha="right", fontsize=7.3)
axC.axhline(9.5, color="black", lw=0.8)
axC.set_xlabel("Clonal complex (MRSA/MSSA counts)")
cbar = fig.colorbar(im, ax=axC, fraction=0.045, pad=0.03)
cbar.set_label("MRSA − MSSA prevalence (percentage points)", fontsize=7.2)
cbar.ax.tick_params(labelsize=6.5)

# ---------------------------------------------------------------------------
# D — repertoire size with effect size and CC-adjusted estimate
# ---------------------------------------------------------------------------
axD = fig.add_subplot(row2[0, 1])
panel_text(axD, "D", "Reaction repertoire size")
data = [fdf.loc[fdf.group == "MRSA", "n_reactions"].dropna().values,
        fdf.loc[fdf.group == "MSSA", "n_reactions"].dropna().values]
bp = axD.boxplot(data, patch_artist=True, widths=0.55, showfliers=False,
                 medianprops=dict(color="black", lw=1.0),
                 boxprops=dict(lw=0.7), whiskerprops=dict(lw=0.7), capprops=dict(lw=0.7))
for patch, color in zip(bp["boxes"], [COL_MRSA, COL_MSSA]):
    patch.set_facecolor(color); patch.set_alpha(0.35)
axD.set_xticklabels(["MRSA\n(n=1,699)", "MSSA\n(n=2,000)"])
axD.set_ylabel("Reactions per model")
r = dstat
axD.text(0.02, 0.97,
         f"median +{r.median_diff:.0f} (95% CI {r.median_diff_ci_low:.0f}–{r.median_diff_ci_high:.0f})\n"
         f"mean {r.mean_diff:.1f} (95% CI {r.mean_diff_ci_low:.1f} to {r.mean_diff_ci_high:.1f})\n"
         f"CC-adjusted {r.CC_adjusted_MRSA_minus_MSSA:.1f} (P={r.CC_adjusted_p:.1e})\n"
         f"Cliff's δ {r.cliffs_delta:.3f}",
         transform=axD.transAxes, ha="left", va="top", fontsize=7.0, color="#555555")

# ---------------------------------------------------------------------------
# E — predicted growth
# ---------------------------------------------------------------------------
axE = fig.add_subplot(row3[0, 0])
panel_text(axE, "E", "Predicted growth capacity (in silico)")
positions = [0.85, 1.15, 2.85, 3.15]
colors = [COL_MRSA, COL_MSSA, COL_MRSA, COL_MSSA]
box_data = [fdf.loc[fdf.group == "MRSA", "growth"], fdf.loc[fdf.group == "MSSA", "growth"],
            fdf.loc[fdf.group == "MRSA", "growth_lactate"], fdf.loc[fdf.group == "MSSA", "growth_lactate"]]
bp2 = axE.boxplot(box_data, positions=positions, patch_artist=True, widths=0.26,
                  showfliers=False, medianprops=dict(color="black", lw=0.8),
                  boxprops=dict(lw=0.6), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
for patch, color in zip(bp2["boxes"], colors):
    patch.set_facecolor(color); patch.set_alpha(0.35)
axE.set_xticks([1.0, 3.0]); axE.set_xticklabels(["Glucose", "Lactate"])
axE.set_ylabel("Predicted biomass flux")
axE.set_xlim(0.45, 3.55)
gl = estat.set_index("condition").loc["Glucose"]
la = estat.set_index("condition").loc["Lactate"]
rawp = raw.set_index("variable")["mannwhitney_p"]
axE.text(0.02, 0.97,
         f"raw P={rawp['growth']:.1e}; CC-adjusted P={gl.CC_adjusted_p:.3f}\n"
         f"raw median +{gl.median_diff:.3f} (95% CI {gl.median_diff_ci_low:.3f}–{gl.median_diff_ci_high:.3f})\n"
         f"all 3,699 optimal; r=0.99; in silico",
         transform=axE.transAxes, ha="left", va="top", fontsize=7.0, color="#555555")

# ---------------------------------------------------------------------------
# F — alluvial summary of lineage adjustment
# ---------------------------------------------------------------------------
axF = fig.add_subplot(row3[0, 1])
panel_text(axF, "F", "Lineage adjustment reshapes the reaction signal")
axF.set_xlim(0, 1); axF.set_ylim(0, 1); axF.axis("off")
# left categories: unadjusted significant 649 / nonsignificant 1761
# right categories: adjusted significant 486 / nonsignificant 1207 / not tested 717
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
# positions
xL, xR = 0.20, 0.80
gap = 0.04


def stack(categories, total, top=0.88, bottom=0.10):
    pos = {}
    y = top
    for name, n, color in categories:
        h = (top - bottom) * n / total
        pos[name] = (y - h, y, h, color)
        y -= h - gap * 0.0
    return pos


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
# shift flows to avoid overlap on each side
# draw rectangles
for name, n, color in left:
    y0, y1, h, c = L[name]
    axF.add_patch(plt.Rectangle((xL - 0.06, y0), 0.06, h, color=c, lw=0.5, ec="white"))
    axF.text(xL - 0.075, (y0 + y1) / 2, f"{name}\n(n={n:,})", ha="right", va="center", fontsize=7.2, color="#333333")
for name, n, color in right:
    y0, y1, h, c = R[name]
    axF.add_patch(plt.Rectangle((xR, y0), 0.06, h, color=c, lw=0.5, ec="white"))
    axF.text(xR + 0.075, (y0 + y1) / 2, f"{name}\n(n={n:,})", ha="left", va="center", fontsize=7.2, color="#333333")
# flow ribbons between source/destination bands; distribute each source's flows within its height
for src, dst, n, color in flows:
    if n == 0:
        continue
    y0s, y1s, hs, cs = L[src]
    # find fraction positions within the source from prior flows
    total_src = 649 if src == left[0][0] else 1761
    # compute a y segment by summing previous flows from this source
    prev = sum(f[2] for f in flows if f[0] == src and f is not None and flows.index(f) < flows.index((src, dst, n, color)))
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
axF.text(0.5, 0.03, "717 reactions had no within-CC variation and could not be tested; they are lineage-fixed and cannot be assigned as resistance effects in this design.",
         ha="center", va="bottom", fontsize=7.0, color="#555555")

fig.suptitle("Lineage-adjusted metabolic repertoire divergence in genomically classified MRSA and MSSA",
             fontsize=16, fontweight="bold", y=0.985)
fig.text(0.5, 0.956,
         "3,699 genomes  |  2,410 filtered reactions  |  unadjusted 177 / 472  |  CC-adjusted 125 / 361 among 1,693 testable  |  717 not tested",
         ha="center", va="top", fontsize=8.8, color="#555555")

out_png = MAIN / "Figure2_metabolic_divergence.png"
out_pdf = PDF / "Figure2_metabolic_divergence.pdf"
out_svg = SVG / "Figure2_metabolic_divergence.svg"
fig.savefig(out_png, bbox_inches="tight", facecolor="white")
fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
fig.savefig(out_svg, bbox_inches="tight", facecolor="white")
print("saved", out_png)
print("saved", out_pdf)
print("saved", out_svg)
