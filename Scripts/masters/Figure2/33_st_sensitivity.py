#!/usr/bin/env python3
"""ST-stratified Mantel-Haenszel sensitivity analysis for Figure 2."""
from pathlib import Path
import re, numpy as np, pandas as pd
from scipy.stats import chi2

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5])); RES = ROOT / "results"
amr = pd.read_csv(RES / "amrfinder_presence_absence_qc3699_bare.tsv", sep="\t", index_col=0)
meta = pd.read_csv(ROOT / "figures/source_data/figure3_population_metadata_3699.csv")
meta["accession"] = meta.accession.astype(str); meta = meta.set_index("accession")
meta["group"] = np.where(((amr.mecA == 1) | (amr.mecC == 1)).reindex(meta.index).values, "MRSA", "MSSA")
rxn = pd.read_csv(RES / "reaction_presence_absence.tsv", sep="\t", index_col=0)
rxn.index = [re.search(r"(GC[AF]_\d+\.\d+)", str(x)).group(1) for x in rxn.index]
rxn = rxn[~rxn.index.duplicated(keep="first")]
filt = pd.read_csv(RES / "mrsa_vs_mssa_metabolic_filtered_CORRECTED.tsv", sep="\t")
rxns = [r for r in filt.reaction if r in rxn.columns]
keep = [g for g in meta.index[meta.mlst_st.notna()] if g in rxn.index]
rxn = rxn.loc[keep, rxns]
grp = meta.loc[keep, "group"].values; st = meta.loc[keep, "mlst_st"].values
strata = sorted(pd.unique(st)); m_mr = grp == "MRSA"; m_ms = grp == "MSSA"
rows = []
for rid in rxns:
    x = rxn[rid].values.astype(int); R = S = 0.0; aE = V = 0.0; P = Q = 0.0; usable = 0
    for s in strata:
        m = st == s
        a = int(np.sum(m & m_mr & (x == 1))); b = int(np.sum(m & m_mr & (x == 0)))
        c = int(np.sum(m & m_ms & (x == 1))); d = int(np.sum(m & m_ms & (x == 0)))
        n = a + b + c + d
        if n < 2 or a + b == 0 or c + d == 0: continue
        R += a * d / n; S += b * c / n
        aE += a - (a + b) * (a + c) / n
        V += (a + b) * (c + d) * (a + c) * (b + d) / (n * n * (n - 1))
        P += (a + d) * a * d / (n * n); Q += (b + c) * b * c / (n * n); usable += 1
    chi = aE ** 2 / V if V > 0 else np.nan
    p = chi2.sf(chi, 1) if np.isfinite(chi) else np.nan
    OR = R / S if R > 0 and S > 0 else (np.inf if R > 0 else 0.0)
    rows.append((rid, usable, OR, p))
out = pd.DataFrame(rows, columns=["reaction", "n_st_strata", "MH_odds_ratio", "MH_p"])
q = out.MH_p.values; valid = np.isfinite(q); out["MH_p_adjusted"] = np.nan
xx = q[valid]; order = np.argsort(xx); adj = xx[order] * len(xx) / np.arange(1, len(xx) + 1)
adj = np.minimum.accumulate(adj[::-1])[::-1]; adj = np.minimum(adj, 1.0)
tmp = np.empty(len(xx)); tmp[order] = adj; out.loc[valid, "MH_p_adjusted"] = tmp
out["direction"] = np.where(~valid, "Not tested", np.where(out.MH_p_adjusted >= .05, "Not significant",
                      np.where(out.MH_odds_ratio > 1, "MRSA-enriched", "MSSA-enriched")))
out.to_csv(RES / "metabolic_ST_adjusted_association.tsv", sep="\t", index=False)
print(out.direction.value_counts().to_dict())
print("assigned ST genomes", len(keep), "STs", len(strata))
print(out.sort_values("MH_p_adjusted").head(15).to_string(index=False))
