#!/usr/bin/env python3
"""Figure 3 v5: align D SCCmec categories with C, keep non-mec profiles."""
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5])); SRC = ROOT / "figures" / "source_data"
amr = pd.read_csv(ROOT / "results" / "amrfinder_presence_absence_qc3699_bare.tsv", sep="\t", index_col=0)
meta = pd.read_csv(SRC / "figure2_methicillin_determinant_metadata.csv").set_index("accession")
meta["group"] = np.where((meta.mecA_detected) | (meta.mecC_detected), "MRSA", "MSSA")
amr = amr.loc[meta.index]
excluded = ["mepA", "tet(38)", "blaI", "blaR1", "mecI", "mecR1"]
acquired = [g for g in amr.columns if g not in excluded]
non_mec = [g for g in acquired if g not in ["mecA", "mecC", "mecC2"]]
prev = amr[non_mec].sum().sort_values(ascending=False)
var = prev.head(20).index.tolist()
bits = amr[var].astype(int)
profile = bits.astype(str).agg("".join, axis=1)
counts = profile.value_counts(); top_ids = counts.head(20).index.tolist()
scc = meta["sccmec_cge"].fillna("Not Assigned")
def cat(x):
    if x == "Not Assigned": return "Not assigned"
    if x.startswith("SCCmec_type_IV(2B&5)"): return "IV(2B&5)"
    if x.startswith("SCCmec_type_IV(2B)"): return "IV(2B)"
    if x.startswith("SCCmec_type_II"): return "II(2A)"
    if x.startswith("SCCmec_type_V(5C2&5)"): return "V(5C2&5)"
    if x.startswith("SCCmec_type_III"): return "III(3A)"
    if x.startswith("SCCmec_type_I("): return "I(1B)"
    if x.startswith("SCCmec_type_V(5C2)"): return "V(5C2)"
    return "Other SCCmec"
comp = scc.map(cat)
cats = ["Not assigned", "IV(2B)", "II(2A)", "V(5C2&5)", "III(3A)", "I(1B)", "V(5C2)", "IV(2B&5)", "Other SCCmec"]
rows = []
for i, p in enumerate(top_ids, 1):
    idx = profile.index[profile == p]
    row = {"profile_id": f"P{i}", "genomes": int(len(idx))}
    vc = comp.loc[idx].value_counts()
    for cc in cats:
        row[cc] = int(vc.get(cc, 0))
    rows.append(row)
pd.DataFrame(rows).to_csv(SRC / "figure3_v5_panelD_sccmec.csv", index=False)
# copy profiles/matrix/summary from v4
for f in ["figure3_v4_panelD_profiles.csv", "figure3_v4_panelD_matrix.csv", "figure3_v4_panelD_summary.csv"]:
    pd.read_csv(SRC / f).to_csv(SRC / f.replace("v4", "v5"), index=False)
print("wrote v5 D; cats", cats)
print(pd.DataFrame(rows).head().to_string(index=False))
