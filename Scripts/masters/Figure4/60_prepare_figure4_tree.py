#!/usr/bin/env python3
"""Prepare Figure 4C tree annotations and main A/B source."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5])); SRC = ROOT/"figures"/"source_data"; RES = ROOT/"results"
amr = pd.read_csv(RES/"amrfinder_presence_absence_qc3699_bare.tsv", sep="\t", index_col=0)
meta = pd.read_csv(SRC/"figure2_methicillin_determinant_metadata.csv").set_index("accession")
meta["group"] = np.where(meta.mecA_detected | meta.mecC_detected, "MRSA", "MSSA")
meta["mec"] = np.where(meta.mecC_detected & ~meta.mecA_detected, "mecC-only",
                       np.where(meta.mecA_detected, "mecA-positive", "neither"))
meta["CC"] = meta.mlst_cc.fillna("Unassigned")
top_cc = meta.CC.value_counts().head(8).index.tolist()
meta["CC_group"] = np.where(meta.CC.isin(top_cc), meta.CC, "Other CC")
meta["SCCmec"] = meta.sccmec_cge.fillna("Not assigned")
top_scc = meta.SCCmec.value_counts().head(7).index.tolist()
meta["SCCmec_group"] = np.where(meta.SCCmec.isin(top_scc), meta.SCCmec, "Other SCCmec")
meta.loc[meta.SCCmec=="Not assigned", "SCCmec_group"] = "Not assigned"
# non-mec acquired burden
excluded = ["mepA", "tet(38)", "blaI", "blaR1", "mecI", "mecR1"]
acquired = [g for g in amr.columns if g not in excluded]
non_mec = [g for g in acquired if g not in ["mecA", "mecC", "mecC2"]]
meta["AMR_burden"] = amr[non_mec].sum(axis=1).reindex(meta.index).values
r = pd.read_csv(RES/"top40_reactions_subset_CORRECTED.tsv", sep="\t").set_index("genome")
for rid, name in [("meta_R_NOX","NOX"),("meta_R_NADH10","NADH10"),("meta_R_MALLAC","MALLAC"),("meta_R_FE2t2pp","FE2t2pp")]:
    meta[name] = r[rid].reindex(meta.index).fillna(0).astype(int).values
ann = meta.reset_index()[["accession","group","mec","CC","CC_group","SCCmec","SCCmec_group","AMR_burden","NOX","NADH10","MALLAC","FE2t2pp"]]
ann = ann.rename(columns={"accession":"genome"})
ann.to_csv(SRC/"figure4_tree_annotations.csv", index=False)
print(ann.shape); print(ann[["group","mec","CC_group","SCCmec_group"]].apply(pd.Series.value_counts).to_string())
print("burden", ann.AMR_burden.describe().to_dict())
print("CC top", top_cc); print("SCC top", top_scc)
