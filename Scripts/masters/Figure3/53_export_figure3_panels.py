#!/usr/bin/env python3
"""Export standalone Figure 3 panels for manual assembly (BioRender)."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
SRC = ROOT / "figures" / "source_data"
OUT = ROOT / "figures" / "main" / "figure_3"
LAB = OUT / "labeled"; CLEAN = OUT / "clean"
for d in (OUT, LAB, CLEAN):
    d.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.5, "axes.labelsize": 10.0,
    "axes.titlesize": 10.8, "axes.titleweight": "bold",
    "xtick.labelsize": 9.0, "ytick.labelsize": 9.0, "legend.fontsize": 8.8,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "savefig.dpi": 600, "figure.dpi": 150,
})
COL_MRSA = "#D55E00"; COL_MSSA = "#0072B2"
SCC_PALETTE = {"Not assigned": "#D9D9D9", "IV(2B)": "#0072B2", "II(2A)": "#D55E00",
               "V(5C2&5)": "#009E73", "III(3A)": "#CC79A7", "I(1B)": "#56B4E9",
               "V(5C2)": "#E69F00", "IV(2B&5)": "#F0E442", "Other SCCmec": "#332288"}

a = pd.read_csv(SRC / "figure3_v3_panelA_acquired.csv")
b = pd.read_csv(SRC / "figure3_v3_panelB_class_acquired.csv")
c = pd.read_csv(SRC / "figure3_v3_panelC_sccmec_cc_counts.csv", index_col=0)
cpct = pd.read_csv(SRC / "figure3_v3_panelC_sccmec_cc_pct.csv", index_col=0)
prev = pd.read_csv(SRC / "figure3_v4_panelC_prevalence.csv").set_index("cc")
e = pd.read_csv(SRC / "figure3_v5_panelD_profiles.csv")
emat = pd.read_csv(SRC / "figure3_v5_panelD_matrix.csv")
escc = pd.read_csv(SRC / "figure3_v5_panelD_sccmec.csv")
comp_cats = ["Not assigned", "IV(2B)", "II(2A)", "V(5C2&5)", "III(3A)", "I(1B)", "V(5C2)", "IV(2B&5)", "Other SCCmec"]


def panel_title(ax, letter, title, title_x=0.055):
    ax.text(-0.02, 1.05, letter, transform=ax.transAxes, fontsize=15, fontweight="bold",
            va="bottom", ha="left")
    ax.text(-0.02 + title_x, 1.044, title, transform=ax.transAxes, fontsize=10.5,
            fontweight="bold", va="bottom", ha="left")


def save(fig, stem, labeled):
    folder = LAB if labeled else CLEAN
    fig.savefig(folder / f"{stem}.png", bbox_inches="tight", facecolor="white")
    fig.savefig(folder / f"{stem}.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", stem)


def plot_a(ax, labeled):
    aa = a.sort_values("overall_n")
    y = np.arange(len(aa))
    ax.hlines(y, aa.MSSA_pct, aa.MRSA_pct, color="#BDBDBD", lw=1.0)
    ax.scatter(aa.MSSA_pct, y, s=32, color=COL_MSSA, zorder=3, label="MSSA (n=2,000)")
    ax.scatter(aa.MRSA_pct, y, s=32, color=COL_MRSA, zorder=3, label="MRSA (n=1,699)")
    ax.set_yticks(y); ax.set_yticklabels([f"{g} ({int(n):,})" for g, n in zip(aa.gene, aa.overall_n)], fontsize=8.6)
    ax.set_xlim(-2, 102); ax.set_xlabel("Genomes carrying gene (%)")
    ax.legend(loc="lower right", frameon=False, fontsize=7.8)
    ax.grid(axis="x", alpha=0.18); ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    if labeled:
        panel_title(ax, "A", "Acquired AMR determinant prevalence in MRSA and MSSA")


def plot_b(ax, labeled):
    bb = b.sort_values("overall_n")
    y = np.arange(len(bb))
    ax.hlines(y, bb.MSSA_pct, bb.MRSA_pct, color="#BDBDBD", lw=1.0)
    ax.scatter(bb.MSSA_pct, y, s=32, color=COL_MSSA, zorder=3, label="MSSA (n=2,000)")
    ax.scatter(bb.MRSA_pct, y, s=32, color=COL_MRSA, zorder=3, label="MRSA (n=1,699)")
    ax.legend(loc="lower right", bbox_to_anchor=(0.99, 0.08), frameon=False, fontsize=7.8)
    ax.set_yticks(y); ax.set_yticklabels([f"{cc} ({int(n):,})" for cc, n in zip(bb.resistance_class, bb.overall_n)], fontsize=8.6)
    ax.set_xlim(-2, 102); ax.set_xlabel("Genomes with class annotation (%)")
    ax.grid(axis="x", alpha=0.18); ax.set_axisbelow(True)
    ax.text(0.98, 0.02, "Classes non-exclusive; annotations, not phenotypes", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=6.9, color="#555555")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    if labeled:
        from matplotlib.lines import Line2D as _L2D
    ax.legend(handles=[
        _L2D([0], [0], marker="o", color="w", markerfacecolor=COL_MSSA, markersize=5.6, label="MSSA (n=2,000)"),
        _L2D([0], [0], marker="o", color="w", markerfacecolor=COL_MRSA, markersize=5.6, label="MRSA (n=1,699)"),
    ], loc="lower right", bbox_to_anchor=(0.99, 0.085), frameon=False, fontsize=7.8)
    panel_title(ax, "B", "AMR-associated gene prevalence by antimicrobial class")


def plot_c(ax, fig, labeled):
    mat = cpct.values
    im = ax.imshow(mat, aspect="auto", cmap="Blues", vmin=0, vmax=100)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if v >= 1:
                ax.text(j, i, f"{v:.0f}%", ha="center", va="center", fontsize=8.3,
                        color="white" if v > 55 else "#222222")
    ax.set_xticks(np.arange(len(c.columns))); ax.set_xticklabels(c.columns, rotation=25, ha="right", fontsize=8.2)
    ax.set_yticks(np.arange(len(c.index)))
    ax.set_yticklabels([f"{x}\n{int(prev.loc[x, 'sccmec_assigned'])}/{int(prev.loc[x, 'total'])} ({prev.loc[x, 'prevalence_pct']:.0f}%)" for x in c.index], fontsize=7.8)
    ax.set_xlabel("SCCmec type"); ax.set_ylabel("Clonal complex (SCCmec-assigned)")
    cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cbar.set_label("Within-CC SCCmec composition (%)", fontsize=8.2, labelpad=10)
    cbar.ax.tick_params(labelsize=7.3)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    if labeled:
        panel_title(ax, "C", "SCCmec type distribution across major clonal complexes")


def plot_d_components(ax1, ax2, ax3, ax4, labeled, composite=False):
    yy = np.arange(len(e))
    ax1.barh(yy, e.genomes, color="#4D4D4D", height=0.55)
    ax1.set_yticks(yy); ax1.set_yticklabels(e.profile_id, fontsize=8.4); ax1.invert_yaxis()
    ax1.set_xlabel("Genomes"); ax1.set_title("Profile size", fontsize=8.8, fontweight="bold", pad=4)
    for i, v in enumerate(e.genomes):
        ax1.text(v + 7, i, f"{int(v):,}", va="center", ha="left", fontsize=6.7)
    ax1.set_xlim(0, e.genomes.max() * 1.35)
    mr = e.MRSA.values / e.genomes.values * 100
    ax2.barh(yy, mr, color=COL_MRSA, height=0.55)
    ax2.barh(yy, 100 - mr, left=mr, color=COL_MSSA, height=0.55)
    ax2.set_yticks([]); ax2.invert_yaxis(); ax2.set_xlim(0, 100)
    ax2.set_xlabel("MRSA / MSSA (%)")
    from matplotlib.patches import Patch
    ax2.legend(handles=[Patch(facecolor=COL_MRSA, label="MRSA"), Patch(facecolor=COL_MSSA, label="MSSA")],
               loc="upper center", bbox_to_anchor=(0.5, -0.115), ncol=2, frameon=False,
               fontsize=7.6, handlelength=1.1, columnspacing=0.9); ax2.set_title("MRSA / MSSA", fontsize=8.8, fontweight="bold", pad=4)
    ax2.legend(handles=[Patch(facecolor=COL_MRSA, label="MRSA"), Patch(facecolor=COL_MSSA, label="MSSA")],
               loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, frameon=False, fontsize=6.8)
    M = emat.drop(columns=["profile_id"]).values.astype(float)
    ax3.imshow(M, aspect="auto", cmap="Blues", vmin=0, vmax=1)
    ax3.set_yticks([]); ax3.set_xticks(np.arange(M.shape[1]))
    ax3.set_xticklabels(emat.columns[1:], rotation=90, ha="center", va="top", fontsize=7.2)
    ax3.set_title("AMR genes", fontsize=8.8, fontweight="bold", pad=4)
    ax3.legend(handles=[Patch(facecolor="#0B3C6D", label="Gene present"), Patch(facecolor="#EAEAEA", edgecolor="#CCCCCC", label="Gene absent")],
               loc="upper left", bbox_to_anchor=(0.0, -0.44), ncol=2, frameon=False,
               fontsize=7.6, handlelength=1.1, columnspacing=1.0)
    ax3.set_xlabel("20 non-mec acquired AMR genes", labelpad=8)
    scc = escc.set_index("profile_id").loc[e.profile_id]
    tot = scc[comp_cats].sum(axis=1).values
    left = np.zeros(len(scc))
    for cat in comp_cats:
        vals = scc[cat].values / tot * 100
        ax4.barh(np.arange(len(scc)), vals, left=left, color=SCC_PALETTE[cat], height=0.62, label=cat)
        left += vals
    ax4.set_yticks([]); ax4.invert_yaxis(); ax4.set_xlim(0, 100)
    ax4.set_xlabel("SCCmec composition (%)"); ax4.set_title("SCCmec composition", fontsize=8.8, fontweight="bold", pad=4)
    ax4.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, frameon=False, fontsize=7.0)
    for axx in [ax1, ax2, ax3, ax4]:
        axx.spines["top"].set_visible(False); axx.spines["right"].set_visible(False)
        for i in range(1, len(e), 2):
            axx.axhspan(i - 0.5, i + 0.5, color="#F4F4F4", zorder=0)
    for i in range(len(e) - 1):
        ax3.axhline(i + 0.5, color="#E6E6E6", lw=0.3)


def make_panel_a():
    for labeled in [True, False]:
        fig = plt.figure(figsize=(7.2, 5.6))
        ax = fig.add_subplot(111)
        plot_a(ax, labeled)
        save(fig, "Figure3A_acquired_AMR", labeled)


def make_panel_b():
    for labeled in [True, False]:
        fig = plt.figure(figsize=(7.2, 5.1))
        ax = fig.add_subplot(111)
        plot_b(ax, labeled)
        save(fig, "Figure3B_class_annotations", labeled)


def make_panel_c():
    for labeled in [True, False]:
        fig = plt.figure(figsize=(9.0, 5.0))
        ax = fig.add_subplot(111)
        plot_c(ax, fig, labeled)
        save(fig, "Figure3C_sccmec_cc", labeled)


def make_panel_d():
    for labeled in [True, False]:
        fig = plt.figure(figsize=(14.5, 6.8))
        gs = GridSpec(1, 4, figure=fig, left=0.07, right=0.985, top=0.86, bottom=0.31,
                      width_ratios=[0.13, 0.15, 0.45, 0.27], wspace=0.05)
        ax1 = fig.add_subplot(gs[0, 0]); ax2 = fig.add_subplot(gs[0, 1])
        ax3 = fig.add_subplot(gs[0, 2]); ax4 = fig.add_subplot(gs[0, 3])
        plot_d_components(ax1, ax2, ax3, ax4, labeled, composite=True)
        if labeled:
            pos = ax1.get_position()
            fig.text(pos.x0 - 0.03, pos.y1 + 0.025, "D", fontsize=15, fontweight="bold", va="bottom", ha="left")
            fig.text(pos.x0 + 0.01, pos.y1 + 0.025, "AMR profiles and SCCmec composition", fontsize=10.5, fontweight="bold", va="bottom", ha="left")
        save(fig, "Figure3D_AMR_profiles_SCCmec", labeled)


def make_d_components():
    specs = {
        "D1": ("Figure3D1_profile_size", 2.8, 6.4, 0),
        "D2": ("Figure3D2_MRSA_MSSA", 2.8, 6.4, 1),
        "D3": ("Figure3D3_AMR_genes", 6.0, 6.4, 2),
        "D4": ("Figure3D4_SCCmec_composition", 4.6, 6.4, 3),
    }
    for key, (stem, w, h, idx) in specs.items():
        for labeled in [True, False]:
            fig = plt.figure(figsize=(w, h)); ax = fig.add_subplot(111)
            yy = np.arange(len(e))
            if idx == 0:
                ax.barh(yy, e.genomes, color="#4D4D4D", height=0.55)
                ax.set_yticks(yy); ax.set_yticklabels(e.profile_id, fontsize=8.5); ax.invert_yaxis()
                ax.set_xlabel("Genomes"); ax.set_xlim(0, e.genomes.max() * 1.35)
                for i, v in enumerate(e.genomes): ax.text(v + 7, i, f"{int(v):,}", va="center", ha="left", fontsize=6.8)
            elif idx == 1:
                mr = e.MRSA.values / e.genomes.values * 100
                ax.barh(yy, mr, color=COL_MRSA, height=0.55); ax.barh(yy, 100 - mr, left=mr, color=COL_MSSA, height=0.55)
                ax.set_yticks([]); ax.set_xlim(0, 100); ax.invert_yaxis(); ax.set_xlabel("MRSA / MSSA (%)")
                ax.legend(handles=[Patch(facecolor=COL_MRSA, label="MRSA"), Patch(facecolor=COL_MSSA, label="MSSA")],
                          loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=2, frameon=False, fontsize=7.4)
            elif idx == 2:
                M = emat.drop(columns=["profile_id"]).values.astype(float)
                ax.imshow(M, aspect="auto", cmap="Blues", vmin=0, vmax=1)
                ax.set_yticks([]); ax.set_xticks(np.arange(M.shape[1]))
                ax.set_xticklabels(emat.columns[1:], rotation=90, ha="center", va="top", fontsize=7.4)
                ax.set_xlabel("20 non-mec acquired AMR genes", labelpad=8)
            else:
                scc = escc.set_index("profile_id").loc[e.profile_id]
                tot = scc[comp_cats].sum(axis=1).values
                left = np.zeros(len(scc))
                for cat in comp_cats:
                    vals = scc[cat].values / tot * 100
                    ax.barh(np.arange(len(scc)), vals, left=left, color=SCC_PALETTE[cat], height=0.62, label=cat)
                    left += vals
                ax.set_yticks([]); ax.invert_yaxis(); ax.set_xlim(0, 100); ax.set_xlabel("SCCmec composition (%)")
                ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=3, frameon=False, fontsize=7.0)
            ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
            if idx in (1, 2, 3):
                for i in range(1, len(e), 2): ax.axhspan(i - 0.5, i + 0.5, color="#F4F4F4", zorder=0)
            if idx == 2:
                for i in range(len(e) - 1): ax.axhline(i + 0.5, color="#E6E6E6", lw=0.3)
            if labeled:
                titles = {"D1": "Profile size", "D2": "MRSA / MSSA", "D3": "AMR genes", "D4": "SCCmec composition"}
                panel_title(ax, key, titles[key], title_x=0.18)
            save(fig, stem, labeled)


make_panel_a()
make_panel_b()
make_panel_c()
make_panel_d()
make_d_components()
print("done")
