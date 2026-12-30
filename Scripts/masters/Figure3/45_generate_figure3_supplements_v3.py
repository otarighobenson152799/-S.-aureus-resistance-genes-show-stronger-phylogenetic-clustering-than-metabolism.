#!/usr/bin/env python3
"""Figure 3 v3 supplements: S4 SCCmec profiles/distribution, S5 excluded genes, S6 CC-adjusted AMR."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
SRC = ROOT / "figures" / "source_data"
SUP = ROOT / "figures" / "supplementary"
PDF = ROOT / "figures" / "pdf"
SVG = ROOT / "figures" / "svg"
for d in (SUP, PDF, SVG):
    d.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9.5,
    "axes.titlesize": 10.5, "axes.titleweight": "bold",
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8.2,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "savefig.dpi": 300, "figure.dpi": 150,
})
COL_MRSA = "#D55E00"; COL_MSSA = "#0072B2"


def save(fig, name):
    fig.savefig(SUP / f"{name}.png", bbox_inches="tight", facecolor="white")
    fig.savefig(PDF / f"{name}.pdf", bbox_inches="tight", facecolor="white")
    fig.savefig(SVG / f"{name}.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", name)


# S4: SCCmec x mec and SCCmec distribution
cross = pd.read_csv(SRC / "figure3_amr_panelD_sccmec_profile_crosscheck.csv")
cross = cross.rename(columns={"sccmec_cge": "sccmec", "None detected": "Neither detected",
                              "mecA": "mecA-only", "mecC": "mecC-only"})
profiles = ["Neither detected", "mecA-only", "mecC-only", "mecA+mecC2"]
cross["total"] = cross[profiles].sum(axis=1)
cross = cross.sort_values("total", ascending=False)
scc = pd.read_csv(SRC / "figure3_amr_panelD_sccmec_counts.csv").sort_values("genomes")
fig = plt.figure(figsize=(13, 7))
gs = GridSpec(1, 2, figure=fig, left=0.10, right=0.98, top=0.87, bottom=0.16, width_ratios=[1.1, 1], wspace=0.35)
ax1 = fig.add_subplot(gs[0, 0])
M = cross[profiles].values.astype(float)
im = ax1.imshow(np.log10(M + 1), aspect="auto", cmap="Blues", vmin=0, vmax=np.log10(2001))
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        v = int(M[i, j])
        if v > 0:
            ax1.text(j, i, f"{v:,}", ha="center", va="center", fontsize=6.8,
                     color="white" if v > 200 else "#222222")
ax1.set_xticks(np.arange(4)); ax1.set_xticklabels([f"{p}\n(n={int(cross[p].sum()):,})" for p in profiles], fontsize=7.4)
ax1.set_yticks(np.arange(len(cross)))
ax1.set_yticklabels([x.replace("SCCmec_type_", "").replace("Not Assigned", "Not assigned") for x in cross.sccmec], fontsize=7.4)
ax1.set_title("A. SCCmec type by mec determinant", loc="left")
ax1.set_xlabel("Methicillin-resistance determinant profile"); ax1.set_ylabel("SCCmec type")
ax1.text(0.99, -0.20, "One SCCmec IV(2B) CC1 genome is mecA/mecC-negative (Neither detected); retained.",
         transform=ax1.transAxes, ha="right", va="top", fontsize=6.8, color="#555555")
ax2 = fig.add_subplot(gs[0, 1])
ax2.barh(scc.label, scc.genomes, color="#2166AC", height=0.65)
ax2.set_xlabel("Number of genomes"); ax2.set_title("B. SCCmec type distribution", loc="left")
for i, v in enumerate(scc.genomes):
    ax2.text(v + 18, i, f"{int(v):,}", va="center", ha="left", fontsize=7.0)
ax2.set_xlim(0, scc.genomes.max() * 1.25)
fig.suptitle("Supplementary Figure S3. SCCmec determinant profiles and SCCmec type distribution",
             fontsize=14, fontweight="bold", y=0.985)
fig.text(0.5, 0.94, "SCCmec assigned 1,700; Not assigned 1,999. One SCCmec IV(2B) CC1 genome lacks detectable mecA/mecC; retained and flagged.",
         ha="center", va="top", fontsize=7.6, color="#555555")
save(fig, "FigureS3_sccmec_profiles_distribution")

# S5: excluded widespread/intrinsic and regulatory determinants
s5 = pd.read_csv(SRC / "figure3_v3_panelS5_excluded.csv").sort_values("overall_n", ascending=True)
fig = plt.figure(figsize=(8, 4.2))
ax = fig.add_subplot(111)
y = np.arange(len(s5))
ax.hlines(y, s5.MSSA_pct, s5.MRSA_pct, color="#BDBDBD", lw=1.2)
ax.scatter(s5.MSSA_pct, y, s=42, color=COL_MSSA, label="MSSA")
ax.scatter(s5.MRSA_pct, y, s=42, color=COL_MRSA, label="MRSA")
ax.set_yticks(y); ax.set_yticklabels([f"{g} (n={int(n):,})" for g, n in zip(s5.gene, s5.overall_n)], fontsize=8.2)
ax.set_xlim(-2, 102); ax.set_xlabel("Genomes carrying gene (%)")
ax.legend(loc="lower right", frameon=False)
ax.set_title("Supplementary Figure S5. Widespread/intrinsic and regulatory determinants excluded from acquired-gene panels",
             fontsize=11, loc="left", pad=14)
fig.text(0.5, 0.92, "mepA/tet(38) are widespread/intrinsic; blaI/blaR1/mecI/mecR1 are regulatory components of the blaZ/mecA systems.",
         ha="center", va="top", fontsize=7.4, color="#555555")
save(fig, "FigureS5_excluded_determinants")

# S6: CC-adjusted acquired AMR associations
s6 = pd.read_csv(SRC / "figure3_v4_panelS6_mh.csv")
sig = s6[s6.direction.isin(["MRSA-enriched", "MSSA-enriched"])].copy()
sig["neglog"] = -np.log10(sig.MH_p_adjusted.clip(lower=1e-300))
sig = sig.sort_values(["log2_or", "MH_p_adjusted"], ascending=True).reset_index(drop=True)
fig = plt.figure(figsize=(10, 8.5))
ax = fig.add_subplot(111)
y = np.arange(len(sig))
for yy, (_, r) in enumerate(sig.iterrows()):
    color = COL_MRSA if r.direction == "MRSA-enriched" else COL_MSSA
    x = r.log2_or
    lo = np.log2(r.MH_ci_low) if np.isfinite(r.MH_ci_low) and r.MH_ci_low > 0 else np.nan
    hi = np.log2(r.MH_ci_high) if np.isfinite(r.MH_ci_high) and r.MH_ci_high > 0 else np.nan
    if not np.isfinite(x):
        x = 5 if r.MH_odds_ratio > 1 else -5
    if np.isfinite(lo) and np.isfinite(hi):
        ax.plot([lo, hi], [yy, yy], color="#888888", lw=1.0)
    ax.scatter(x, yy, s=38, color=color, zorder=3)
ax.axvline(0, color="#777777", lw=0.8, ls="--")
ax.set_yticks(y); ax.set_yticklabels(sig.gene, fontsize=8.0)
ax.set_xlabel("log2 CC-adjusted Mantel–Haenszel OR (MRSA vs MSSA)")
ax.set_ylabel("Acquired AMR gene")
ax.set_xlim(-5.5, 6.5)
fig.suptitle("Supplementary Figure S6. CC-adjusted MRSA/MSSA associations of acquired AMR genes",
             fontsize=14, fontweight="bold", y=0.985)
fig.text(0.5, 0.94, "28 significant of 64 non-mec acquired genes: 27 MRSA-enriched (red), 1 MSSA-enriched (blue); 33 not significant; 3 not tested. mecA/mecC excluded. 3,133 CC-assigned genomes; 21 CC strata; CMH; BH FDR.",
         ha="center", va="top", fontsize=7.3, color="#555555")
save(fig, "FigureS6_cc_adjusted_amr_genes")

# S7: SCCmec diversity within major CCs
div = pd.read_csv(SRC / "figure3_v4_panelS7_diversity.csv")
fig = plt.figure(figsize=(13, 5.5))
gs = GridSpec(1, 4, figure=fig, left=0.09, right=0.98, top=0.83, bottom=0.16, wspace=0.45)
metrics = [("richness", "SCCmec type richness"), ("shannon", "Shannon diversity"),
           ("simpson", "Simpson diversity (1-D)"), ("unassigned_pct", "SCCmec Not assigned (%)")]
for k, (col, title) in enumerate(metrics):
    ax = fig.add_subplot(gs[0, k])
    ax.barh(div.cc, div[col], color="#2166AC", height=0.62)
    ax.invert_yaxis()
    ax.set_xlabel(title, fontsize=8.5)
    ax.set_title(title, fontsize=9, fontweight="bold", pad=4)
    ax.tick_params(axis="y", labelsize=7.8)
    xlims = {"richness": (0, 11.5), "shannon": (0, 1.7), "simpson": (0, 0.9), "unassigned_pct": (0, 100)}
    ax.set_xlim(*xlims[col])
    if col in ["richness", "shannon", "simpson"]:
        for i, v in enumerate(div[col]):
            ax.text(v + (0.15 if col != "shannon" else 0.04), i, f"{v:.2f}" if col != "richness" else f"{int(v)}",
                    va="center", ha="left", fontsize=6.6)
    else:
        for i, v in enumerate(div[col]):
            ax.text(v + 0.8, i, f"{v:.1f}%", va="center", ha="left", fontsize=6.6)
fig.suptitle("Supplementary Figure S7. SCCmec diversity within major clonal complexes", fontsize=14, fontweight="bold", y=0.985)
fig.text(0.5, 0.935, "Diversity among SCCmec-assigned genomes per CC; Not assigned proportion among all genomes per CC. n: CC8 617/818, CC5 476/658, CC1 129/254, CC398 126/170, CC22 54/89, CC59 48/76, CC45 32/285, CC30 30/285 (assigned/total).",
         ha="center", va="top", fontsize=7.0, color="#555555")
save(fig, "FigureS7_sccmec_diversity")

# S8: acquired AMR burden MRSA vs MSSA, CC-adjusted
b = pd.read_csv(SRC / "figure3_v4_panelS8_burden.csv")
st = pd.read_csv(SRC / "figure3_v4_panelS8_burden_stats.csv").iloc[0]
fig = plt.figure(figsize=(7, 5.8))
ax = fig.add_subplot(111)
data = [b.loc[b.group == "MRSA", "burden"].values, b.loc[b.group == "MSSA", "burden"].values]
bp = ax.boxplot(data, patch_artist=True, widths=0.5, showfliers=False,
                medianprops=dict(color="black", lw=1.0), boxprops=dict(lw=0.7),
                whiskerprops=dict(lw=0.7), capprops=dict(lw=0.7))
for patch, color in zip(bp["boxes"], [COL_MRSA, COL_MSSA]):
    patch.set_facecolor(color); patch.set_alpha(0.35)
ax.set_xticklabels(["MRSA\n(n=1,699)" if False else "MRSA\n(CC-assigned n=1,699)", "MSSA\n(CC-assigned n=2,000)"])
ax.set_ylabel("Additional acquired AMR genes per genome\n(mecA/mecC excluded)")
fig.suptitle("Supplementary Figure S8. Acquired AMR burden in MRSA and MSSA", fontsize=14, fontweight="bold", y=0.985)
fig.text(0.5, 0.015,
         f"median MRSA {st.MRSA_median:.0f} vs MSSA {st.MSSA_median:.0f}; median difference {st.median_diff:.0f}; "
         f"raw mean difference {st.mean_diff:.2f} (95% CI {st.mean_ci_low:.2f} to {st.mean_ci_high:.2f}); "
         f"CC-adjusted MRSA−MSSA {st.CC_adjusted_MRSA_minus_MSSA:.2f} (95% CI {st.CC_adjusted_ci_low:.2f} to {st.CC_adjusted_ci_high:.2f}; P={st.CC_adjusted_p:.1e}).",
         ha="center", va="bottom", fontsize=7.0, color="#555555")
fig.text(0.5, 0.935, "64 non-mec acquired AMR genes; 3,133 CC-assigned genomes; CC-fixed-effects OLS.", ha="center", va="top", fontsize=7.0, color="#555555")
save(fig, "FigureS8_acquired_amr_burden")
print("done")
