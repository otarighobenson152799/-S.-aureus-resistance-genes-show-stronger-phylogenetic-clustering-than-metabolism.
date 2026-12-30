#!/usr/bin/env python3
"""Prepare Figure 3 v3: acquired determinants, SCCmec x CC, and CC-adjusted AMR genes."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
SRC = ROOT / "figures" / "source_data"
RES = ROOT / "results"

amr = pd.read_csv(RES / "amrfinder_presence_absence_qc3699_bare.tsv", sep="\t", index_col=0)
meta = pd.read_csv(SRC / "figure2_methicillin_determinant_metadata.csv").set_index("accession")
meta["group"] = np.where((meta.mecA_detected) | (meta.mecC_detected), "MRSA", "MSSA")
amr = amr.loc[meta.index]

# exclude intrinsic/widespread and regulatory determinants from "acquired"
excluded = ["mepA", "tet(38)", "blaI", "blaR1", "mecI", "mecR1"]
acquired = [g for g in amr.columns if g not in excluded]
print("acquired", len(acquired), "excluded", excluded)

# A: top 20 acquired genes by overall prevalence, MRSA vs MSSA
prev = amr[acquired].sum().sort_values(ascending=False)
top = prev.head(20).index.tolist()
rows = []
for g in top:
    m = amr.loc[meta.group == "MRSA", g]; s = amr.loc[meta.group == "MSSA", g]
    rows.append({"gene": g, "overall_n": int(amr[g].sum()), "overall_pct": amr[g].mean() * 100,
                 "MRSA_n": int(m.sum()), "MSSA_n": int(s.sum()),
                 "MRSA_pct": m.mean() * 100, "MSSA_pct": s.mean() * 100,
                 "diff_MRSA_minus_MSSA": (m.mean() - s.mean()) * 100})
a_df = pd.DataFrame(rows).sort_values("overall_n", ascending=True)
a_df.to_csv(SRC / "figure3_v3_panelA_acquired.csv", index=False)

# B: class annotations from acquired genes only
rec = pd.read_csv(SRC / "figure2_v2_amr_records.csv")
rec["accession"] = rec["genome"].str.replace("_genomic", "", regex=False)
stem = dict(zip(meta["genome"].str.replace("_genomic", "", regex=False), meta.index))
rec["accession"] = rec["accession"].map(stem).fillna(rec["accession"])
rec = rec[rec["Element symbol"].isin(acquired)].copy()
rec["class"] = rec["Class"].astype(str).str.split("/")
rec = rec.explode("class")
rec["class"] = rec["class"].str.strip()
rec = rec.drop_duplicates(["accession", "class"])
rec = rec[rec["accession"].isin(meta.index)]
rows = []
for c, g in rec.groupby("class"):
    idx = g.accession.unique()
    m = meta.loc[idx].group.eq("MRSA").sum(); s = meta.loc[idx].group.eq("MSSA").sum()
    rows.append({"resistance_class": c, "overall_n": len(idx), "overall_pct": len(idx) / 3699 * 100,
                 "MRSA_n": int(m), "MSSA_n": int(s),
                 "MRSA_pct": m / 1699 * 100, "MSSA_pct": s / 2000 * 100,
                 "diff_MRSA_minus_MSSA": (m / 1699 - s / 2000) * 100})
b = pd.DataFrame(rows).sort_values("overall_n", ascending=True)
b.to_csv(SRC / "figure3_v3_panelB_class_acquired.csv", index=False)

# C: SCCmec type distribution across major CCs (SCCmec-assigned only)
scc = meta.copy()
scc["scc"] = scc["sccmec_cge"].fillna("Not Assigned")
scc["cc"] = scc["mlst_cc"]
scc = scc[(scc["scc"] != "Not Assigned") & scc["cc"].notna()].copy()
top_ccs = scc.cc.value_counts().head(8).index.tolist()
# short SCCmec labels
def short(x):
    return x.replace("SCCmec_type_", "")
scc["scc_short"] = scc.scc.map(short)
top_types = scc.scc_short.value_counts().head(7).index.tolist()
scc["scc_group"] = np.where(scc.scc_short.isin(top_types), scc.scc_short, "Other SCCmec")
c = pd.crosstab(scc.cc, scc.scc_group).reindex(index=top_ccs, fill_value=0)
# ensure all columns
for t in top_types + ["Other SCCmec"]:
    if t not in c.columns:
        c[t] = 0
c = c[top_types + ["Other SCCmec"]]
c.to_csv(SRC / "figure3_v3_panelC_sccmec_cc_counts.csv")
cc_counts = pd.DataFrame({"cc": top_ccs, "sccmec_assigned": [int((scc.cc == x).sum()) for x in top_ccs]})
cc_counts.to_csv(SRC / "figure3_v3_panelC_cc_counts.csv", index=False)
c_pct = c.div(c.sum(axis=1), axis=0) * 100
c_pct.to_csv(SRC / "figure3_v3_panelC_sccmec_cc_pct.csv")
print("C top CCs", top_ccs, "types", top_types)
print(c)

# S6: CC-stratified Mantel-Haenszel for acquired genes, MRSA vs MSSA
keep = meta.index[meta.mlst_cc.notna()]
keep = [g for g in keep if g in amr.index]
A = amr.loc[keep, acquired]
grp = meta.loc[keep, "group"].values; cc = meta.loc[keep, "mlst_cc"].values
strata = sorted(pd.unique(cc)); m_mr = grp == "MRSA"; m_ms = grp == "MSSA"
rows = []
for rid in acquired:
    x = A[rid].values.astype(int); R = S = 0.0; aE = V = 0.0; P = Q = 0.0; usable = 0
    for s in strata:
        m = cc == s
        a = int(np.sum(m & m_mr & (x == 1))); bb = int(np.sum(m & m_mr & (x == 0)))
        c_ = int(np.sum(m & m_ms & (x == 1))); d = int(np.sum(m & m_ms & (x == 0)))
        n = a + bb + c_ + d
        if n < 2 or a + bb == 0 or c_ + d == 0:
            continue
        R += a * d / n; S += bb * c_ / n
        aE += a - (a + bb) * (a + c_) / n
        V += (a + bb) * (c_ + d) * (a + c_) * (bb + d) / (n * n * (n - 1))
        P += (a + d) * a * d / (n * n); Q += (bb + c_) * bb * c_ / (n * n); usable += 1
    chi = aE ** 2 / V if V > 0 else np.nan
    p = chi2.sf(chi, 1) if np.isfinite(chi) else np.nan
    if R > 0 and S > 0:
        OR = R / S
        var_log = P / (2 * R ** 2) + Q / (2 * S ** 2)
        ci_low = np.exp(np.log(OR) - 1.96 * np.sqrt(var_log))
        ci_high = np.exp(np.log(OR) + 1.96 * np.sqrt(var_log))
    elif R > 0:
        OR, ci_low, ci_high = np.inf, np.nan, np.nan
    else:
        OR, ci_low, ci_high = 0.0, np.nan, np.nan
    rows.append({"gene": rid, "n_cc_strata": usable, "MH_odds_ratio": OR, "MH_ci_low": ci_low,
                 "MH_ci_high": ci_high, "MH_p": p})
out = pd.DataFrame(rows)
q = out.MH_p.values; valid = np.isfinite(q); out["MH_p_adjusted"] = np.nan
xx = q[valid]; order = np.argsort(xx); adj = xx[order] * len(xx) / np.arange(1, len(xx) + 1)
adj = np.minimum.accumulate(adj[::-1])[::-1]; adj = np.minimum(adj, 1.0)
tmp = np.empty(len(xx)); tmp[order] = adj; out.loc[valid, "MH_p_adjusted"] = tmp
out["direction"] = np.where(~valid, "Not tested", np.where(out.MH_p_adjusted >= .05, "Not significant",
                      np.where(out.MH_odds_ratio > 1, "MRSA-enriched", "MSSA-enriched")))
out["log2_or"] = np.log2(out.MH_odds_ratio.replace([0, np.inf], np.nan))
# add raw prevalence / overall
raw = a_df[["gene", "overall_n", "MRSA_pct", "MSSA_pct"]]
out = out.merge(raw, on="gene", how="left")
out.to_csv(SRC / "figure3_v3_panelS6_mh.csv", index=False)
print("S6", out.direction.value_counts().to_dict())

# S5: excluded intrinsic/widespread and regulatory determinants
rows = []
for g in excluded:
    m = amr.loc[meta.group == "MRSA", g]; s = amr.loc[meta.group == "MSSA", g]
    rows.append({"gene": g, "overall_n": int(amr[g].sum()), "overall_pct": amr[g].mean() * 100,
                 "MRSA_pct": m.mean() * 100, "MSSA_pct": s.mean() * 100,
                 "category": "widespread/intrinsic" if g in ["mepA", "tet(38)"] else "regulatory"})
pd.DataFrame(rows).to_csv(SRC / "figure3_v3_panelS5_excluded.csv", index=False)

# D: profile counts already have MRSA/MSSA; copy E tables with v3 names
for src, dst in [("figure3_v2_panelE_profiles.csv", "figure3_v3_panelD_profiles.csv"),
                 ("figure3_v2_panelE_matrix.csv", "figure3_v3_panelD_matrix.csv"),
                 ("figure3_v2_panelE_sccmec.csv", "figure3_v3_panelD_sccmec.csv"),
                 ("figure3_v2_panelE_summary.csv", "figure3_v3_panelD_summary.csv")]:
    pd.read_csv(SRC / src).to_csv(SRC / dst, index=False)
print("done")
