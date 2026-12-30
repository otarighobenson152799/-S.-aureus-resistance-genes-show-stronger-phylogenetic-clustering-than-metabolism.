#!/usr/bin/env python3
"""Export Figure 2 v3 panels as standalone images for manual assembly (e.g. BioRender)."""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import PathPatch
from matplotlib.path import Path as MPath
from matplotlib.colors import TwoSlopeNorm

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
SRC = ROOT / "figures" / "source_data"
OUT = ROOT / "figures" / "main" / "figure_2"
LAB = OUT / "labeled"
CLEAN = OUT / "clean"
for d in (OUT, LAB, CLEAN):
    d.mkdir(parents=True, exist_ok=True)

COL_MRSA = "#B2182B"
COL_MSSA = "#2166AC"
COL_NS = "#BDBDBD"
COL_NOT = "#7A7A7A"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.0, "axes.labelsize": 9.7,
    "axes.titlesize": 10.8, "axes.titleweight": "bold",
    "xtick.labelsize": 8.4, "ytick.labelsize": 8.4, "legend.fontsize": 8.5,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "savefig.dpi": 300, "figure.dpi": 150,
})

a = pd.read_csv(SRC / "figure2_panelA_cc_adjusted.csv")
b = pd.read_csv(SRC / "figure2_panelB_functional_classes.csv")
be = pd.read_csv(SRC / "figure2_panelB_enrichment.csv")
cc = pd.read_csv(SRC / "figure2_panelC_within_cc.csv")
cc_counts = pd.read_csv(SRC / "figure2_panelC_cc_counts.csv")
fdf = pd.read_csv(SRC / "figure2_panelEF_network_growth.csv")
b = b.merge(be[["category", "n_tested", "proportion_significant", "prop_ci_low",
                "prop_ci_high", "fisher_or", "fisher_p", "fisher_p_adjusted"]],
            on="category", how="left")
bb = b.iloc[::-1].reset_index(drop=True)


def panel_title(ax, letter, title, title_x=0.052):
    ax.text(-0.02, 1.07, letter, transform=ax.transAxes, fontsize=16, fontweight="bold",
            va="bottom", ha="left", color="#111111")
    ax.text(title_x, 1.064, title, transform=ax.transAxes, fontsize=11,
            fontweight="bold", va="bottom", ha="left", color="#111111")


def save(fig, name, clean=False):
    folder = CLEAN if clean else LAB
    fig.savefig(folder / f"{name}.png", dpi=300, bbox_inches="tight", facecolor="white")
    if not clean:
        fig.savefig(folder / f"{name}.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", folder / f"{name}.png")


# --- A -----------------------------------------------------------------------
def draw_A(ax, show_title):
    test = a[a.MH_p_adjusted.notna()].copy()
    test["log2_or"] = test.log2_or.fillna(pd.Series(np.where(test.MH_odds_ratio == 0, -5, 5), index=test.index))
    test["neglog"] = -np.log10(test.MH_p_adjusted.clip(lower=1e-300))
    test["category"] = np.where(test.MH_p_adjusted >= 0.05, "Not significant",
                                np.where(test.MH_odds_ratio > 1, "MRSA-enriched", "MSSA-enriched"))
    handles = {}
    for cat, color, alpha, z in [("Not significant", COL_NS, 0.55, 1),
                                 ("MSSA-enriched", COL_MSSA, 0.8, 2),
                                 ("MRSA-enriched", COL_MRSA, 0.8, 3)]:
        s = test[test.category == cat]
        handles[cat] = ax.scatter(s.log2_or, np.minimum(s.neglog, 20), s=9, color=color, alpha=alpha,
                                  edgecolors="none", label=f"{cat} (n={len(s):,})", zorder=z)
    fdr_line = ax.axhline(-np.log10(0.05), color="#777777", lw=0.8, ls="--", label="BH FDR = 0.05")
    ax.legend(handles=[handles["MRSA-enriched"], handles["MSSA-enriched"], handles["Not significant"], fdr_line],
              loc="upper left", frameon=True, facecolor="white", edgecolor="#CCCCCC",
              fontsize=7.2, markerscale=1.4, borderpad=0.35, labelspacing=0.25, handletextpad=0.4)
    ax.axvline(0, color="#777777", lw=0.8, ls="--")
    ax.set_xlim(-5.3, 5.3); ax.set_ylim(0, 21)
    ax.set_xlabel("log2 Mantel–Haenszel OR (MRSA vs MSSA)")
    ax.set_ylabel("−log10 FDR-adjusted P")
    if show_title:
        panel_title(ax, "A", "Reaction divergence after CC adjustment")


for show, suffix, folder in [(True, "Figure2A_reaction_divergence", LAB), (False, "Figure2A_reaction_divergence", CLEAN)]:
    fig = plt.figure(figsize=(5.2, 4.4))
    ax = fig.add_axes([0.19, 0.16, 0.77, 0.77])
    draw_A(ax, show)
    save(fig, f"Figure2A_reaction_divergence", clean=not show)


# --- B -----------------------------------------------------------------------
def draw_B1(ax, show_legend=True, show_ylabel=True):
    yy = np.arange(len(bb))
    ax.barh(yy, bb.MRSA, color=COL_MRSA, height=0.60, label="MRSA")
    ax.barh(yy, bb.MSSA, left=bb.MRSA, color=COL_MSSA, height=0.60, label="MSSA")
    labels = [f"{cat}{' *' if q < 0.05 else ''}" for cat, q in zip(bb.category, bb.fisher_p_adjusted)]
    ax.set_yticks(yy)
    ax.set_yticklabels(labels if show_ylabel else [], fontsize=8.0)
    ax.set_xlabel("Significant reactions")
    if show_legend:
        ax.legend(loc="lower right", frameon=False, ncol=2, fontsize=8.0)
    for i, r in bb.iterrows():
        ax.text(r.total + 2, i, str(int(r.total)), va="center", ha="left", fontsize=7.0, color="#333333")
    ax.set_xlim(0, max(bb.total) + 26)


def draw_B2(ax, show_ylabel=False, show_title=False):
    yy = np.arange(len(bb))
    ax.errorbar(bb.proportion_significant * 100, yy,
                xerr=[(bb.proportion_significant - bb.prop_ci_low) * 100,
                      (bb.prop_ci_high - bb.proportion_significant) * 100],
                fmt="o", color="#444444", ecolor="#888888", ms=4, capsize=2, lw=1.0, zorder=3)
    ax.axvline(486 / 1693 * 100, color="#777777", lw=0.9, ls="--")
    ax.set_xlabel("Significant (% of tested)")
    ax.set_xlim(0, 100)
    ax.tick_params(labelleft=show_ylabel)
    if show_ylabel:
        labels = [f"{cat}{' *' if q < 0.05 else ''}" for cat, q in zip(bb.category, bb.fisher_p_adjusted)]
        ax.set_yticks(yy)
        ax.set_yticklabels(labels, fontsize=8.0)
    if show_title:
        ax.set_title("Proportion significant\n(tested background)", fontsize=8.8, fontweight="bold", pad=4)
    ax.text(486 / 1693 * 100 + 1.5, len(bb) - 0.6, "28.7%", fontsize=7.0, color="#777777", va="top")
    ax.text(0.98, 0.02, "BH FDR * <0.05", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=7.0, color="#555555")


# Composite B
fig = plt.figure(figsize=(7.8, 4.4))
ax1 = fig.add_axes([0.17, 0.17, 0.42, 0.76])
ax2 = fig.add_axes([0.63, 0.17, 0.34, 0.76], sharey=ax1)
draw_B1(ax1)
draw_B2(ax2, show_title=True)
panel_title(ax1, "B", "Functional classes of CC-adjusted reactions")
save(fig, "Figure2B_functional_classes")

fig = plt.figure(figsize=(7.8, 4.4))
ax1 = fig.add_axes([0.17, 0.17, 0.42, 0.76])
ax2 = fig.add_axes([0.63, 0.17, 0.34, 0.76], sharey=ax1)
draw_B1(ax1)
draw_B2(ax2, show_title=False)
save(fig, "Figure2B_functional_classes", clean=True)

# B1
fig = plt.figure(figsize=(4.2, 4.4))
ax = fig.add_axes([0.30, 0.17, 0.66, 0.76])
draw_B1(ax)
panel_title(ax, "B1", "Functional class counts", title_x=0.17)
save(fig, "Figure2B1_functional_class_counts")

fig = plt.figure(figsize=(4.2, 4.4))
ax = fig.add_axes([0.30, 0.17, 0.66, 0.76])
draw_B1(ax)
save(fig, "Figure2B1_functional_class_counts", clean=True)

# B2
fig = plt.figure(figsize=(4.0, 4.4))
ax = fig.add_axes([0.32, 0.17, 0.64, 0.76])
draw_B2(ax, show_ylabel=True)
panel_title(ax, "B2", "Proportion significant\n(tested background)", title_x=0.18)
save(fig, "Figure2B2_functional_class_enrichment")

fig = plt.figure(figsize=(4.0, 4.4))
ax = fig.add_axes([0.32, 0.17, 0.64, 0.76])
draw_B2(ax, show_ylabel=True)
save(fig, "Figure2B2_functional_class_enrichment", clean=True)


# --- C -----------------------------------------------------------------------
def draw_C(ax, fig, show_title):
    ccs = list(cc_counts.cc)
    labels = [f"{r.cc}\n{r.MRSA}/{r.MSSA}" for _, r in cc_counts.iterrows()] + ["", "All\n1,699/2,000"]
    mat = cc[ccs + ["All"]].values
    mat = np.insert(mat, len(ccs), np.nan, axis=1)
    norm = TwoSlopeNorm(vmin=-60, vcenter=0, vmax=60)
    cax = fig.add_axes([0.93, 0.20, 0.018, 0.68])
    im = ax.imshow(mat, aspect="auto", cmap="RdBu_r", norm=norm)
    im.cmap.set_bad("white")
    ax.set_yticks(np.arange(len(cc)))
    ax.set_yticklabels(cc.short_name.tolist(), fontsize=8.1)
    ax.set_xticks(np.arange(len(labels)))
    ax.set_xticklabels(labels, rotation=0, ha="center", fontsize=6.6)
    ax.axhline(9.5, color="black", lw=0.8)
    ax.set_xlabel("Clonal complex (MRSA/MSSA counts)")
    cbar = fig.colorbar(im, cax=cax)
    cbar.set_label("MRSA − MSSA prevalence (percentage points)", fontsize=8.0)
    cbar.ax.tick_params(labelsize=7.0)
    if show_title:
        panel_title(ax, "C", "Within-CC MRSA−MSSA differences")


fig = plt.figure(figsize=(8.0, 5.4))
ax = fig.add_axes([0.34, 0.20, 0.55, 0.68])
draw_C(ax, fig, True)
save(fig, "Figure2C_within_CC")

fig = plt.figure(figsize=(8.0, 5.4))
ax = fig.add_axes([0.34, 0.20, 0.55, 0.68])
draw_C(ax, fig, False)
save(fig, "Figure2C_within_CC", clean=True)


# --- D -----------------------------------------------------------------------
def draw_D(ax, show_title):
    data = [fdf.loc[fdf.group == "MRSA", "n_reactions"].dropna().values,
            fdf.loc[fdf.group == "MSSA", "n_reactions"].dropna().values]
    bp = ax.boxplot(data, patch_artist=True, widths=0.50, showfliers=False,
                    medianprops=dict(color="black", lw=1.0),
                    boxprops=dict(lw=0.7), whiskerprops=dict(lw=0.7), capprops=dict(lw=0.7))
    for patch, color in zip(bp["boxes"], [COL_MRSA, COL_MSSA]):
        patch.set_facecolor(color); patch.set_alpha(0.35)
    ax.set_xticklabels(["MRSA\n(n=1,699)", "MSSA\n(n=2,000)"])
    ax.set_ylabel("Reactions per model")
    ax.set_xlim(0.55, 2.45)
    if show_title:
        panel_title(ax, "D", "Reaction repertoire size")


for show in (True, False):
    fig = plt.figure(figsize=(5.2, 5.2))
    ax = fig.add_axes([0.20, 0.16, 0.76, 0.77])
    draw_D(ax, show)
    fig.savefig((LAB if show else CLEAN) / "Figure2D_repertoire_size.png", dpi=300,
                bbox_inches="tight", facecolor="white")
    if show:
        fig.savefig(LAB / "Figure2D_repertoire_size.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)


# --- E -----------------------------------------------------------------------
def draw_E(ax, show_title):
    positions = [0.85, 1.15, 2.45, 2.75]
    colors = [COL_MRSA, COL_MSSA, COL_MRSA, COL_MSSA]
    box_data = [fdf.loc[fdf.group == "MRSA", "growth"], fdf.loc[fdf.group == "MSSA", "growth"],
                fdf.loc[fdf.group == "MRSA", "growth_lactate"], fdf.loc[fdf.group == "MSSA", "growth_lactate"]]
    bp2 = ax.boxplot(box_data, positions=positions, patch_artist=True, widths=0.25,
                     showfliers=False, medianprops=dict(color="black", lw=0.8),
                     boxprops=dict(lw=0.6), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
    for patch, color in zip(bp2["boxes"], colors):
        patch.set_facecolor(color); patch.set_alpha(0.35)
    ax.set_xticks([1.0, 2.6]); ax.set_xticklabels(["Glucose", "Lactate"])
    ax.set_ylabel("Predicted biomass flux (model units)")
    ax.set_xlim(0.45, 3.15)
    if show_title:
        panel_title(ax, "E", "Predicted growth capacity (in silico)")


for show in (True, False):
    fig = plt.figure(figsize=(5.2, 5.0))
    ax = fig.add_axes([0.25, 0.16, 0.71, 0.77])
    draw_E(ax, show)
    fig.savefig((LAB if show else CLEAN) / "Figure2E_predicted_growth.png", dpi=300,
                bbox_inches="tight", facecolor="white")
    if show:
        fig.savefig(LAB / "Figure2E_predicted_growth.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)


# --- F -----------------------------------------------------------------------
def draw_F(ax, show_title):
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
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
    L = {}; y = 0.88
    for name, n, color in left:
        h = 0.78 * n / 2410; L[name] = (y - h, y, h, color); y -= h + 0.02
    R = {}; y = 0.88
    for name, n, color in right:
        h = 0.78 * n / 2410; R[name] = (y - h, y, h, color); y -= h + 0.02
    for name, n, color in left:
        y0, y1, h, c = L[name]
        ax.add_patch(plt.Rectangle((xL - 0.06, y0), 0.06, h, color=c, lw=0.5, ec="white"))
        ax.text(xL - 0.075, (y0 + y1) / 2, f"{name}\n(n={n:,})", ha="right", va="center", fontsize=8.0, color="#333333")
    for name, n, color in right:
        y0, y1, h, c = R[name]
        ax.add_patch(plt.Rectangle((xR, y0), 0.06, h, color=c, lw=0.5, ec="white"))
        ax.text(xR + 0.075, (y0 + y1) / 2, f"{name}\n(n={n:,})", ha="left", va="center", fontsize=8.0, color="#333333")
    for src, dst, n, color in flows:
        if n == 0:
            continue
        y0s, y1s, hs, cs = L[src]
        total_src = 649 if src == left[0][0] else 1761
        prev = sum(f[2] for f in flows if f[0] == src and flows.index(f) < flows.index((src, dst, n, color)))
        fs = y0s + hs * prev / total_src; fe = fs + hs * n / total_src
        y0d, y1d, hd, cd = R[dst]
        total_dst = {"CC-adjusted\nsignificant": 486, "CC-adjusted\nnot significant": 1207, "Not tested\nwithin CC": 717}[dst]
        prev_d = sum(f[2] for f in flows if f[1] == dst and flows.index(f) < flows.index((src, dst, n, color)))
        ds = y1d - hd * prev_d / total_dst; de = ds - hd * n / total_dst
        verts = [(xL, fs), (xL + 0.22, fs), (xR - 0.22, ds), (xR, ds),
                 (xR, de), (xR - 0.22, de), (xL + 0.22, fe), (xL, fe), (xL, fs)]
        codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4,
                 MPath.LINETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CLOSEPOLY]
        ax.add_patch(PathPatch(MPath(verts, codes), facecolor=color, alpha=0.65, lw=0))
        ax.text(0.71, (ds + de) / 2, str(n), ha="center", va="center", fontsize=7.2, color="#222222",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85), zorder=5)
    ax.text(0.5, 0.02, "717 reactions had no within-CC variation and could not be tested; they are lineage-fixed and cannot be assigned as resistance effects in this design.",
            ha="center", va="bottom", fontsize=7.4, color="#555555")
    if show_title:
        panel_title(ax, "F", "Lineage adjustment reshapes the reaction signal")


for show in (True, False):
    fig = plt.figure(figsize=(7.8, 5.0))
    ax = fig.add_axes([0.02, 0.04, 0.96, 0.88])
    draw_F(ax, show)
    fig.savefig((LAB if show else CLEAN) / "Figure2F_lineage_flow.png", dpi=300,
                bbox_inches="tight", facecolor="white")
    if show:
        fig.savefig(LAB / "Figure2F_lineage_flow.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)

print("done")
