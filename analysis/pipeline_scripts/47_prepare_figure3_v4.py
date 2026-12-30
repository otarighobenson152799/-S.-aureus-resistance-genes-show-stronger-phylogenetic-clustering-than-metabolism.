#!/usr/bin/env python3
"""Figure 3 v4: non-mec profiles, C prevalence, S6 excluding mec, S7 diversity, S8 burden."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2
import statsmodels.formula.api as smf

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
SRC = ROOT / "figures" / "source_data"; RES = ROOT / "results"
amr = pd.read_csv(RES / "amrfinder_presence_absence_qc3699_bare.tsv", sep="\t", index_col=0)
meta = pd.read_csv(SRC / "figure2_methicillin_determinant_metadata.csv").set_index("accession")
meta["group"] = np.where((meta.mecA_detected) | (meta.mecC_detected), "MRSA", "MSSA")
amr = amr.loc[meta.index]

excluded = ["mepA", "tet(38)", "blaI", "blaR1", "mecI", "mecR1"]
acquired = [g for g in amr.columns if g not in excluded]
# classification table
class_rows = []
for g in amr.columns:
    if g in ["mepA", "tet(38)"]:
        cat = "widespread/intrinsic"
    elif g in ["blaI", "blaR1", "mecI", "mecR1"]:
        cat = "regulatory"
    else:
        cat = "acquired"
    class_rows.append({"gene": g, "category": cat, "overall_n": int(amr[g].sum()),
                       "overall_pct": amr[g].mean() * 100})
cls = pd.DataFrame(class_rows).sort_values(["category", "overall_n"], ascending=[True, False])
cls.to_csv(SRC / "figure3_v4_amr_gene_classification.csv", index=False)

# non-mec acquired genes and profiles
non_mec = [g for g in acquired if g not in ["mecA", "mecC", "mecC2"]]
prev = amr[non_mec].sum().sort_values(ascending=False)
var = prev.head(20).index.tolist()
print("non-mec acquired", len(non_mec), "top20", var)
bits = amr[var].astype(int)
profile = bits.astype(str).agg("".join, axis=1)
counts = profile.value_counts()
top_ids = counts.head(20).index.tolist()
scc_comp = meta["sccmec_cge"].fillna("Not Assigned")
def comp_cat(x):
    if x == "Not Assigned": return "Not assigned"
    if x.startswith("SCCmec_type_IV(2B)"): return "IV(2B)"
    if x.startswith("SCCmec_type_II"): return "II(2A)"
    if x.startswith("SCCmec_type_V(5C2&5)"): return "V(5C2&5)"
    if x.startswith("SCCmec_type_III"): return "III(3A)"
    if x.startswith("SCCmec_type_I("): return "I(1B)"
    if x.startswith("SCCmec_type_XI"): return "XI(8E)"
    return "Other SCCmec"
comp = scc_comp.map(comp_cat)
comp_cats = ["Not assigned", "IV(2B)", "II(2A)", "V(5C2&5)", "III(3A)", "I(1B)", "XI(8E)", "Other SCCmec"]
rows = []
for i, p in enumerate(top_ids, 1):
    idx = profile.index[profile == p]
    rows.append({"profile_id": f"P{i}", "profile_bits": p, "genomes": int(len(idx)),
                 "MRSA": int((meta.loc[idx, "group"] == "MRSA").sum()),
                 "MSSA": int((meta.loc[idx, "group"] == "MSSA").sum()),
                 "top_sccmec": comp.loc[idx].value_counts().index[0],
                 "top_sccmec_n": int(comp.loc[idx].value_counts().iloc[0])})
e = pd.DataFrame(rows)
e.to_csv(SRC / "figure3_v4_panelD_profiles.csv", index=False)
mat = pd.DataFrame([[int(ch) for ch in p] for p in e.profile_bits], columns=var)
mat.insert(0, "profile_id", e.profile_id)
mat.to_csv(SRC / "figure3_v4_panelD_matrix.csv", index=False)
comp_rows = []
for i, p in enumerate(top_ids, 1):
    idx = profile.index[profile == p]
    row = {"profile_id": f"P{i}", "genomes": int(len(idx))}
    vc = comp.loc[idx].value_counts()
    for c in comp_cats:
        row[c] = int(vc.get(c, 0))
    comp_rows.append(row)
pd.DataFrame(comp_rows).to_csv(SRC / "figure3_v4_panelD_sccmec.csv", index=False)
pd.DataFrame({"metric": ["top20_profiles", "top20_genomes", "top20_fraction", "other_profiles", "other_genomes", "total_profiles", "total_genomes"],
              "value": [len(top_ids), int(e.genomes.sum()), e.genomes.sum() / 3699, len(counts) - len(top_ids), 3699 - int(e.genomes.sum()), len(counts), 3699]}).to_csv(SRC / "figure3_v4_panelD_summary.csv", index=False)
print("D profiles", len(counts), "top20", e.genomes.sum())

# C prevalence (all CC genomes and SCCmec assigned)
c = pd.read_csv(SRC / "figure3_v3_panelC_sccmec_cc_counts.csv", index_col=0)
ccn = pd.read_csv(SRC / "figure3_v3_panelC_cc_counts.csv").set_index("cc")
meta_cc = meta[meta.mlst_cc.notna()].copy()
total = meta_cc.mlst_cc.value_counts()
prev_rows = []
for cc in c.index:
    n_ass = int(ccn.loc[cc, "sccmec_assigned"]); n_tot = int(total.get(cc, 0))
    prev_rows.append({"cc": cc, "sccmec_assigned": n_ass, "total": n_tot,
                      "prevalence_pct": n_ass / n_tot * 100 if n_tot else np.nan})
pd.DataFrame(prev_rows).to_csv(SRC / "figure3_v4_panelC_prevalence.csv", index=False)
print("C prevalence", prev_rows)

# S6 excluding mecA/mecC/mecC2
keep = [g for g in meta.index[meta.mlst_cc.notna()] if g in amr.index]
A = amr.loc[keep, non_mec]; grp = meta.loc[keep, "group"].values; cc = meta.loc[keep, "mlst_cc"].values
strata = sorted(pd.unique(cc)); m_mr = grp == "MRSA"; m_ms = grp == "MSSA"
def mh_table(genes, data, group, strata_array):
    rows = []
    for rid in genes:
        x = data[rid].values.astype(int); R = S = 0.0; aE = V = 0.0; P = Q = 0.0; usable = 0
        for s in strata:
            m = strata_array == s
            a = int(np.sum(m & m_mr & (x == 1))); bb = int(np.sum(m & m_mr & (x == 0)))
            c_ = int(np.sum(m & m_ms & (x == 1))); d = int(np.sum(m & m_ms & (x == 0)))
            n = a + bb + c_ + d
            if n < 2 or a + bb == 0 or c_ + d == 0: continue
            R += a * d / n; S += bb * c_ / n
            aE += a - (a + bb) * (a + c_) / n
            V += (a + bb) * (c_ + d) * (a + c_) * (bb + d) / (n * n * (n - 1))
            P += (a + d) * a * d / (n * n); Q += (bb + c_) * bb * c_ / (n * n); usable += 1
        chi = aE ** 2 / V if V > 0 else np.nan; p = chi2.sf(chi, 1) if np.isfinite(chi) else np.nan
        if R > 0 and S > 0:
            OR = R / S; var_log = P / (2 * R ** 2) + Q / (2 * S ** 2)
            lo = np.exp(np.log(OR) - 1.96 * np.sqrt(var_log)); hi = np.exp(np.log(OR) + 1.96 * np.sqrt(var_log))
        elif R > 0:
            OR, lo, hi = np.inf, np.nan, np.nan
        else:
            OR, lo, hi = 0.0, np.nan, np.nan
        rows.append({"gene": rid, "n_cc_strata": usable, "MH_odds_ratio": OR,
                     "MH_ci_low": lo, "MH_ci_high": hi, "MH_p": p})
    out = pd.DataFrame(rows)
    q = out.MH_p.values; valid = np.isfinite(q); out["MH_p_adjusted"] = np.nan
    xx = q[valid]; order = np.argsort(xx); adj = xx[order] * len(xx) / np.arange(1, len(xx) + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]; adj = np.minimum(adj, 1.0)
    tmp = np.empty(len(xx)); tmp[order] = adj; out.loc[valid, "MH_p_adjusted"] = tmp
    out["direction"] = np.where(~valid, "Not tested", np.where(out.MH_p_adjusted >= .05, "Not significant",
                      np.where(out.MH_odds_ratio > 1, "MRSA-enriched", "MSSA-enriched")))
    out["log2_or"] = np.log2(out.MH_odds_ratio.replace([0, np.inf], np.nan))
    raw = amr[genes].sum()
    rawdf = pd.DataFrame({"gene": genes, "overall_n": [int(amr[g].sum()) for g in genes],
                          "MRSA_pct": [amr.loc[meta.group == "MRSA", g].mean() * 100 for g in genes],
                          "MSSA_pct": [amr.loc[meta.group == "MSSA", g].mean() * 100 for g in genes]})
    return out.merge(rawdf, on="gene", how="left")
s6 = mh_table(non_mec, A, meta, cc)
s6.to_csv(SRC / "figure3_v4_panelS6_mh.csv", index=False)
print("S6", s6.direction.value_counts().to_dict())

# S7 SCCmec diversity per CC (among SCCmec-assigned); unassigned proportion among all
scc = meta.copy()
scc["scc"] = scc.sccmec_cge.fillna("Not Assigned")
rows = []
for ccv in c.index:
    sub = scc[scc.mlst_cc == ccv]
    n_tot = len(sub); n_ass = int((sub.scc != "Not Assigned").sum()); n_un = n_tot - n_ass
    vc = sub.loc[sub.scc != "Not Assigned", "scc"].value_counts()
    p = vc.values / vc.values.sum() if len(vc) else np.array([])
    shannon = float(-(p * np.log(p)).sum()) if len(p) else np.nan
    simpson = float(1 - (p ** 2).sum()) if len(p) else np.nan
    rows.append({"cc": ccv, "n_total": n_tot, "n_assigned": n_ass, "n_unassigned": n_un,
                 "unassigned_pct": n_un / n_tot * 100, "richness": int(len(vc)),
                 "shannon": shannon, "simpson": simpson})
pd.DataFrame(rows).to_csv(SRC / "figure3_v4_panelS7_diversity.csv", index=False)
print("S7", pd.DataFrame(rows).head().to_string(index=False))

# S8 acquired AMR burden excluding mecA/mecC/mecC2
burden = amr[non_mec].sum(axis=1)
f = pd.DataFrame({"genome": amr.index, "burden": burden.values,
                  "group": meta.group.values, "cc": meta.mlst_cc.values})
f = f[f.cc.notna()]
rng = np.random.default_rng(42)
a = f.loc[f.group == "MRSA", "burden"].values; b = f.loc[f.group == "MSSA", "burden"].values
md = np.median(a) - np.median(b)
boots = np.array([np.median(rng.choice(a, len(a), replace=True)) - np.median(rng.choice(b, len(b), replace=True)) for _ in range(5000)])
diff = a.mean() - b.mean()
from scipy.stats import t
se = np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
df = ((a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b)) ** 2 / ((a.var(ddof=1) / len(a)) ** 2 / (len(a) - 1) + (b.var(ddof=1) / len(b)) ** 2 / (len(b) - 1)))
ci = (diff - t.ppf(.975, df) * se, diff + t.ppf(.975, df) * se)
mod = smf.ols("burden ~ C(group) + C(cc)", data=f).fit()
coef = mod.params["C(group)[T.MSSA]"]; lo, hi = mod.conf_int().loc["C(group)[T.MSSA]"]; p = mod.pvalues["C(group)[T.MSSA]"]
pd.DataFrame([{"MRSA_median": np.median(a), "MSSA_median": np.median(b), "median_diff": md,
               "median_ci_low": np.percentile(boots, 2.5), "median_ci_high": np.percentile(boots, 97.5),
               "MRSA_mean": a.mean(), "MSSA_mean": b.mean(), "mean_diff": diff,
               "mean_ci_low": ci[0], "mean_ci_high": ci[1],
               "CC_adjusted_MRSA_minus_MSSA": -coef, "CC_adjusted_ci_low": -hi, "CC_adjusted_ci_high": -lo,
               "CC_adjusted_p": p}]).to_csv(SRC / "figure3_v4_panelS8_burden_stats.csv", index=False)
f.to_csv(SRC / "figure3_v4_panelS8_burden.csv", index=False)
print("S8", pd.read_csv(SRC / "figure3_v4_panelS8_burden_stats.csv").to_string(index=False))
