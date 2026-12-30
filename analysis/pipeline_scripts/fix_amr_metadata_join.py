#!/usr/bin/env python3
"""Repair the empty ST/lineage/country columns in the AMR metadata table.

The original join used full genome names against metadata short accessions and
left all three columns blank.  This rebuilds the same 74 AMR columns + the
three metadata columns using bare accessions.
"""
import pandas as pd

AMR = "results/amrfinder_presence_absence_qc3699_bare.tsv"
ST = "results/amr_presence_absence_with_st_clean.tsv"
META = "metadata/all_genomes.tsv"
OUT = "results/amr_presence_absence_with_metadata.tsv"

amr = pd.read_csv(AMR, sep="\t", dtype={"genome": str})
st = pd.read_csv(ST, sep="\t", usecols=["genome", "ST"], dtype={"genome": str})
meta = pd.read_csv(META, sep="\t", low_memory=False)
meta["accession"] = (
    meta["accession"].astype(str).str.extract(r"^((?:GC[AF])_\d+\.\d+)")[0]
)

keep_amr = [c for c in amr.columns if c not in {"ST", "lineage", "country"}]
amr = amr[keep_amr].merge(st, on="genome", how="left", validate="one_to_one")
amr = amr.merge(
    meta[["accession", "mlst_cc", "country"]],
    left_on="genome", right_on="accession", how="left", validate="one_to_one"
)
amr = amr.rename(columns={"mlst_cc": "lineage"}).drop(columns=["accession"])
amr = amr[[*keep_amr, "ST", "lineage", "country"]]
amr.to_csv(OUT, sep="\t", index=False)

print("rows:", len(amr))
print("ST filled:", amr["ST"].notna().sum())
print("lineage filled:", amr["lineage"].notna().sum())
print("country filled:", amr["country"].notna().sum())
print("wrote", OUT)
