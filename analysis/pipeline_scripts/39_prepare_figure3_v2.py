#!/usr/bin/env python3
"""Prepare Figure 3 v2: split gene/class prevalence, SCCmec x mec, and profile clusters."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
SRC = ROOT / "figures" / "source_data"
RES = ROOT / "results"

amr = pd.read_csv(RES / "amrfinder_presence_absence_qc3699_bare.tsv", sep="\t", index_col=0)
meta = pd.read_csv(SRC / "figure2_methicillin_determinant_metadata.csv").set_index("accession")
cls = pd.read_csv(SRC / "figure2_v2_class_presence_absence.csv")
meta = pd.read_csv(SRC / "figure2_methicillin_determinant_metadata.csv")
stem_to_acc = dict(zip(meta["genome"].str.replace("_genomic", "", regex=False), meta["accession"]))
cls.columns = ["Class"] + [stem_to_acc.get(str(c).replace("_genomic", ""), str(c)) for c in cls.columns[1:]]
cls = cls.set_index("Class")
meta = meta.set_index("accession")

# groups
meta["group"] = np.where((meta.mecA_detected) | (meta.mecC_detected), "MRSA", "MSSA")
assert len(amr) == 3699 and len(meta) == 3699
amr = amr.loc[meta.index]
cls = cls[meta.index]

# A: top 20 genes by overall prevalence, split by group
prev = amr.sum().sort_values(ascending=False)
top = prev.head(20).index.tolist()
rows = []
for g in top:
    m = amr.loc[meta.group == "MRSA", g]
    s = amr.loc[meta.group == "MSSA", g]
    rows.append({
        "gene": g, "overall_n": int(amr[g].sum()),
        "overall_pct": amr[g].mean() * 100,
        "MRSA_n": int(m.sum()), "MSSA_n": int(s.sum()),
        "MRSA_pct": m.mean() * 100, "MSSA_pct": s.mean() * 100,
        "diff_MRSA_minus_MSSA": (m.mean() - s.mean()) * 100,
    })
a = pd.DataFrame(rows).sort_values("overall_n", ascending=True)
a.to_csv(SRC / "figure3_v2_panelA_genes.csv", index=False)

# B: resistance classes split by group
class_names = cls.index.tolist()
class_T = cls.T
rows = []
for c in class_names:
    m = class_T.loc[meta.group == "MRSA", c]
    s = class_T.loc[meta.group == "MSSA", c]
    rows.append({
        "resistance_class": c, "overall_n": int(class_T[c].sum()),
        "overall_pct": class_T[c].mean() * 100,
        "MRSA_n": int(m.sum()), "MSSA_n": int(s.sum()),
        "MRSA_pct": m.mean() * 100, "MSSA_pct": s.mean() * 100,
        "diff_MRSA_minus_MSSA": (m.mean() - s.mean()) * 100,
    })
b = pd.DataFrame(rows).sort_values("overall_n", ascending=True)
b.to_csv(SRC / "figure3_v2_panelB_classes.csv", index=False)

# C: SCCmec x mec profile
cross = pd.read_csv(SRC / "figure3_amr_panelD_sccmec_profile_crosscheck.csv")
cross = cross.rename(columns={
    "sccmec_cge": "sccmec",
    "None detected": "Neither detected",
    "mecA": "mecA-only",
    "mecC": "mecC-only",
    "mecA+mecC2": "mecA+mecC2",
})
profile_cols = ["Neither detected", "mecA-only", "mecC-only", "mecA+mecC2"]
cross["total"] = cross[profile_cols].sum(axis=1)
cross = cross.sort_values("total", ascending=False)
cross.to_csv(SRC / "figure3_v2_panelC_sccmec_mec.csv", index=False)

# D: SCCmec distribution
scc = pd.read_csv(SRC / "figure3_amr_panelD_sccmec_counts.csv")
scc = scc.sort_values("genomes", ascending=True)
scc.to_csv(SRC / "figure3_v2_panelD_sccmec.csv", index=False)

# E: top 20 AMR profiles (20 variable genes), with SCCmec composition
var = [g for g in prev.index if g not in ["mepA", "tet(38)"]][:20]
bits = amr[var].astype(int)
profile = bits.astype(str).agg("".join, axis=1)
counts = profile.value_counts()
top_ids = counts.head(20).index.tolist()
# SCCmec grouping for composition
scc_comp = meta["sccmec_cge"].fillna("Not Assigned")
def comp_cat(x):
    if x == "Not Assigned":
        return "Not assigned"
    if x.startswith("SCCmec_type_IV(2B)"):
        return "IV(2B)"
    if x.startswith("SCCmec_type_II"):
        return "II(2A)"
    if x.startswith("SCCmec_type_V(5C2&5)"):
        return "V(5C2&5)"
    if x.startswith("SCCmec_type_III"):
        return "III(3A)"
    if x.startswith("SCCmec_type_I("):
        return "I(1B)"
    if x.startswith("SCCmec_type_XI"):
        return "XI(8E)"
    return "Other SCCmec"
comp = scc_comp.map(comp_cat)
comp_cats = ["Not assigned", "IV(2B)", "II(2A)", "V(5C2&5)", "III(3A)", "I(1B)", "XI(8E)", "Other SCCmec"]
rows = []
for i, p in enumerate(top_ids, 1):
    idx = profile.index[profile == p]
    rows.append({
        "profile_id": f"P{i}", "profile_bits": p, "genomes": int(len(idx)),
        "MRSA": int((meta.loc[idx, "group"] == "MRSA").sum()),
        "MSSA": int((meta.loc[idx, "group"] == "MSSA").sum()),
        "top_sccmec": comp.loc[idx].value_counts().index[0],
        "top_sccmec_n": int(comp.loc[idx].value_counts().iloc[0]),
    })
e = pd.DataFrame(rows)
e.to_csv(SRC / "figure3_v2_panelE_profiles.csv", index=False)
mat = pd.DataFrame([[int(ch) for ch in p] for p in e.profile_bits], columns=var)
mat.insert(0, "profile_id", e.profile_id)
mat.to_csv(SRC / "figure3_v2_panelE_matrix.csv", index=False)
comp_rows = []
for i, p in enumerate(top_ids, 1):
    idx = profile.index[profile == p]
    row = {"profile_id": f"P{i}", "genomes": int(len(idx))}
    vc = comp.loc[idx].value_counts()
    for c in comp_cats:
        row[c] = int(vc.get(c, 0))
    comp_rows.append(row)
pd.DataFrame(comp_rows).to_csv(SRC / "figure3_v2_panelE_sccmec.csv", index=False)
summary = pd.DataFrame({
    "metric": ["top20_profiles", "top20_genomes", "top20_fraction", "other_profiles", "other_genomes", "total_profiles", "total_genomes"],
    "value": [len(top_ids), int(e.genomes.sum()), e.genomes.sum() / 3699, len(counts) - len(top_ids), 3699 - int(e.genomes.sum()), len(counts), 3699],
})
summary.to_csv(SRC / "figure3_v2_panelE_summary.csv", index=False)
print("A", a.shape, "B", b.shape, "C", cross.shape, "D", scc.shape, "E", e.shape)
print("profiles", len(counts), "top20 genomes", e.genomes.sum(), "fraction", e.genomes.sum()/3699)
print("var", var)
print(e.head(20).to_string(index=False))
