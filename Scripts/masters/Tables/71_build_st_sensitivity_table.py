#!/usr/bin/env python3
"""Build Supplementary Table S1 — ST-stratified metabolic sensitivity analysis."""
from pathlib import Path
import pandas as pd

ROOT=Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
RES=ROOT/"results"; TAB=ROOT/"figures"/"supplementary_tables"; SRC=ROOT/"figures"/"source_data"
TAB.mkdir(parents=True,exist_ok=True); SRC.mkdir(parents=True,exist_ok=True)
s=pd.read_csv(RES/"metabolic_ST_adjusted_association.tsv",sep="\t")
names=pd.read_csv(RES/"reaction_names_from_models.tsv",sep="\t")
s=s.merge(names[["reaction","reaction_name"]],on="reaction",how="left")
s["reaction_name"]=s["reaction_name"].fillna(s["reaction"])
sig=s[s.MH_p_adjusted<0.05].copy().sort_values(["MH_p_adjusted","reaction"])
sig4=sig[["reaction","MH_odds_ratio","MH_p_adjusted","direction"]].copy()
sig4.columns=["Reaction","MH_odds_ratio","FDR","Direction"]
sig4.to_csv(TAB/"Supplementary_Table_S1_ST_sensitivity_significant.csv",index=False)
full=s[["reaction","reaction_name","n_st_strata","MH_odds_ratio","MH_p","MH_p_adjusted","direction"]].copy()
full.columns=["Reaction","Reaction_name","ST_strata","MH_odds_ratio","MH_p","FDR","Direction"]
full.to_csv(TAB/"Supplementary_Table_S1_ST_sensitivity_full.csv",index=False)
summary=pd.DataFrame([
 ("ST-stratified Mantel–Haenszel sensitivity", "42 ST strata"),
 ("Filtered reactions", int(len(s))),
 ("Testable", int(s.MH_p_adjusted.notna().sum())),
 ("Not tested", int(s.MH_p_adjusted.isna().sum())),
 ("FDR < 0.05", int(len(sig))),
 ("MRSA-enriched", int((sig.direction=="MRSA-enriched").sum())),
 ("MSSA-enriched", int((sig.direction=="MSSA-enriched").sum())),
 ("Not significant (tested)", int((s.direction=="Not significant").sum())),
],columns=["Metric","Value"])
with pd.ExcelWriter(TAB/"Supplementary_Table_S1_ST_sensitivity.xlsx",engine="openpyxl") as w:
    summary.to_excel(w,sheet_name="Summary",index=False)
    sig4.to_excel(w,sheet_name="Significant_4col",index=False)
    full.to_excel(w,sheet_name="Full",index=False)
print("significant",len(sig),"testable",s.MH_p_adjusted.notna().sum(),"not tested",s.MH_p_adjusted.isna().sum())
print(sig.direction.value_counts().to_dict())
