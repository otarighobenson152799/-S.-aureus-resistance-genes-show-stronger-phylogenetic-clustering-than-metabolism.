#!/usr/bin/env python3
"""Lineage-adjusted (CC-stratified Mantel-Haenszel) reaction associations."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy.stats import chi2

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
RES = ROOT / "results"

amr = pd.read_csv(RES / "amrfinder_presence_absence_qc3699_bare.tsv", sep="\t", index_col=0)
meta = pd.read_csv(ROOT / "figures" / "source_data" / "figure3_population_metadata_3699.csv")
meta["accession"] = meta["accession"].astype(str)
meta = meta.set_index("accession")
meta["group"] = np.where(((amr.mecA == 1) | (amr.mecC == 1)).reindex(meta.index).values, "MRSA", "MSSA")

rxn = pd.read_csv(RES / "reaction_presence_absence.tsv", sep="\t", index_col=0)
rxn.index = [re.search(r"(GC[AF]_\d+\.\d+)", str(x)).group(1) for x in rxn.index]
rxn = rxn[~rxn.index.duplicated(keep="first")]
filtered = pd.read_csv(RES / "mrsa_vs_mssa_metabolic_filtered_CORRECTED.tsv", sep="\t")
rxns = [r for r in filtered.reaction.tolist() if r in rxn.columns]

# assigned clonal complexes only
keep = meta.index[meta.mlst_cc.notna()]
keep = [g for g in keep if g in rxn.index]
rxn = rxn.loc[keep, rxns]
grp = meta.loc[keep, "group"].values
cc = meta.loc[keep, "mlst_cc"].values
strata = sorted(pd.unique(cc))

# Precompute stratum masks and group masks
m_mrsa = grp == "MRSA"
m_mssa = grp == "MSSA"
rows = []
for rid in rxns:
    x = rxn[rid].values.astype(int)
    R = S = 0.0
    sum_a_minus_E = 0.0
    sum_V = 0.0
    P = Q = 0.0
    usable = 0
    for c in strata:
        m = cc == c
        a = int(np.sum(m & m_mrsa & (x == 1)))
        b = int(np.sum(m & m_mrsa & (x == 0)))
        c_ = int(np.sum(m & m_mssa & (x == 1)))
        d = int(np.sum(m & m_mssa & (x == 0)))
        n = a + b + c_ + d
        if n < 2:
            continue
        if a + b == 0 or c_ + d == 0:
            continue
        R += a * d / n
        S += b * c_ / n
        E = (a + b) * (a + c_) / n
        V = (a + b) * (c_ + d) * (a + c_) * (b + d) / (n * n * (n - 1))
        sum_a_minus_E += a - E
        sum_V += V
        P += (a + d) * a * d / (n * n)
        Q += (b + c_) * b * c_ / (n * n)
        usable += 1
    chi = (sum_a_minus_E ** 2 / sum_V) if sum_V > 0 else np.nan
    p = chi2.sf(chi, 1) if np.isfinite(chi) else np.nan
    if R > 0 and S > 0:
        OR = R / S
        var_log = P / (2 * R ** 2) + Q / (2 * S ** 2)
        lo = np.exp(np.log(OR) - 1.96 * np.sqrt(var_log))
        hi = np.exp(np.log(OR) + 1.96 * np.sqrt(var_log))
    elif R > 0:
        OR, lo, hi = np.inf, np.nan, np.nan
    else:
        OR, lo, hi = 0.0, np.nan, np.nan
    rows.append((rid, usable, OR, lo, hi, p))

out = pd.DataFrame(rows, columns=["reaction", "n_cc_strata", "MH_odds_ratio", "MH_ci_low", "MH_ci_high", "MH_p"])
# BH over the testable reactions; reactions without within-CC variation are
# "Not tested" rather than being forced to non-significance.
p = out.MH_p.values
valid = np.isfinite(p)
out["MH_p_adjusted"] = np.nan
xx = p[valid]
order = np.argsort(xx)
adj = xx[order] * len(xx) / np.arange(1, len(xx) + 1)
adj = np.minimum.accumulate(adj[::-1])[::-1]
adj = np.minimum(adj, 1.0)
tmp = np.empty(len(xx)); tmp[order] = adj
out.loc[valid, "MH_p_adjusted"] = tmp
out["direction"] = np.where(~valid, "Not tested",
                           np.where(out.MH_p_adjusted >= 0.05, "Not significant",
                                    np.where(out.MH_odds_ratio > 1, "MRSA-enriched", "MSSA-enriched")))
out.to_csv(RES / "metabolic_CC_adjusted_association.tsv", sep="\t", index=False)
print(out.shape, out.direction.value_counts().to_dict())
print(out.sort_values("MH_p_adjusted").head(20).to_string(index=False))

# Summary / overlap with the unadjusted test, used by the Figure 2 summary panel.
un = pd.read_csv(RES / "mrsa_vs_mssa_metabolic_filtered_CORRECTED.tsv", sep="\t")
un["unadj"] = np.where(un.p_adjusted >= 0.05, "Not significant",
                       np.where(un.odds_ratio > 1, "MRSA-enriched", "MSSA-enriched"))
ov = un[["reaction", "unadj"]].merge(out[["reaction", "direction", "MH_p_adjusted"]], on="reaction")
summary = pd.DataFrame({
    "stage": ["unadjusted", "unadjusted", "unadjusted", "CC-adjusted", "CC-adjusted", "CC-adjusted", "CC-adjusted"],
    "category": ["MRSA-enriched", "MSSA-enriched", "Not significant", "MRSA-enriched", "MSSA-enriched", "Not significant", "Not tested"],
    "n": [int((ov.unadj == "MRSA-enriched").sum()), int((ov.unadj == "MSSA-enriched").sum()),
          int((ov.unadj == "Not significant").sum()), int((ov.direction == "MRSA-enriched").sum()),
          int((ov.direction == "MSSA-enriched").sum()), int((ov.direction == "Not significant").sum()),
          int((ov.direction == "Not tested").sum())],
})
summary.to_csv(RES / "metabolic_CC_adjustment_summary.tsv", sep="\t", index=False)
flow = pd.DataFrame({
    "from": ["unadjusted_significant", "unadjusted_significant", "unadjusted_significant",
             "unadjusted_nonsignificant", "unadjusted_nonsignificant", "unadjusted_nonsignificant"],
    "to": ["adjusted_significant", "adjusted_nonsignificant", "not_tested",
           "adjusted_significant", "adjusted_nonsignificant", "not_tested"],
    "n": [int(((ov.unadj != "Not significant") & (ov.direction.isin(["MRSA-enriched", "MSSA-enriched"]))).sum()),
          int(((ov.unadj != "Not significant") & (ov.direction == "Not significant")).sum()),
          int(((ov.unadj != "Not significant") & (ov.direction == "Not tested")).sum()),
          int(((ov.unadj == "Not significant") & (ov.direction.isin(["MRSA-enriched", "MSSA-enriched"]))).sum()),
          int(((ov.unadj == "Not significant") & (ov.direction == "Not significant")).sum()),
          int(((ov.unadj == "Not significant") & (ov.direction == "Not tested")).sum())],
})
flow.to_csv(RES / "metabolic_CC_adjustment_flow.tsv", sep="\t", index=False)
print(summary.to_string(index=False))
print(flow.to_string(index=False))
