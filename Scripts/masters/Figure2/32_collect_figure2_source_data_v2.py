#!/usr/bin/env python3
"""Collect Figure 2 v3 (lineage-adjusted, enriched) source tables into one workbook."""
from pathlib import Path
import pandas as pd

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5])); SRC = ROOT / "figures" / "source_data"
OUT = SRC / "Figure2_source_data.xlsx"
sheets = {
    "A_CC_adjusted": ("figure2_panelA_cc_adjusted.csv", "CC-stratified Mantel-Haenszel association results for 2,410 filtered reactions."),
    "B_functional_classes": ("figure2_panelB_functional_classes.csv", "Functional classes of the 486 CC-adjusted significant reactions."),
    "B_CC_significant": ("figure2_panelB_cc_significant_categories.csv", "Reaction-level classes and effects for the 486 significant reactions."),
    "B_enrichment": ("figure2_panelB_enrichment.csv", "Fisher exact category enrichment vs the 1,693 testable background, with BH FDR."),
    "B_tested_categories": ("figure2_panelB_tested_categories.csv", "All 1,693 testable reactions with functional classes and significance."),
    "C_within_CC": ("figure2_panelC_within_cc.csv", "Within-CC MRSA-MSSA prevalence differences for top 10 + top 10 unadjusted reactions."),
    "C_CC_counts": ("figure2_panelC_cc_counts.csv", "MRSA/MSSA sample counts for the eight CCs in panel C."),
    "D_repertoire_stats": ("figure2_panelD_repertoire_stats.csv", "Effect sizes and CC-fixed-effects model for reaction repertoire size."),
    "E_growth_stats": ("figure2_panelE_growth_stats.csv", "Effect sizes and CC-fixed-effects models for predicted growth."),
    "F_flow": ("figure2_panelF_flow.csv", "Flow counts for unadjusted vs CC-adjusted reaction associations."),
    "EF_network_growth": ("figure2_panelEF_network_growth.csv", "Per-genome reaction count and predicted growth."),
    "EF_stats": ("figure2_panelEF_stats.csv", "Raw Mann-Whitney tests for reaction count and growth."),
    "S2_mecc": ("figure2_panelD_mecc.csv", "Exploratory MecC vs mecA top reactions (n=9; Supplementary S2)."),
    "S3_unadjusted": ("figure2_panelA_divergence.csv", "Unadjusted reaction divergence (Supplementary S3)."),
    "S3_top40": ("figure2_panelB_top40.csv", "Full top 20+20 selection and top-40 table."),
    "ST_sensitivity": ("../results/metabolic_ST_adjusted_association.tsv", "ST-stratified sensitivity analysis."),
}
readme = pd.DataFrame({"sheet": list(sheets), "file": [v[0] for v in sheets.values()],
                       "description": [v[1] for v in sheets.values()]})
with pd.ExcelWriter(OUT, engine="openpyxl") as w:
    readme.to_excel(w, sheet_name="README", index=False)
    for sheet, (fname, _) in sheets.items():
        path = (SRC / fname) if not fname.startswith("..") else (ROOT / "results" / Path(fname).name)
        if not path.exists():
            print("SKIP", path); continue
        sep = "\t" if path.suffix == ".tsv" else ","
        pd.read_csv(path, sep=sep).to_excel(w, sheet_name=sheet[:31], index=False)
        print("wrote", sheet)
print("saved", OUT)
