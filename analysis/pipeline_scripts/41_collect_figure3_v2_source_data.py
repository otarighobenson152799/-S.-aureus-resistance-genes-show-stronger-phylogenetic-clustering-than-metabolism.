#!/usr/bin/env python3
"""Collect Figure 3 v2 source tables into one workbook."""
from pathlib import Path
import pandas as pd

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
SRC = ROOT / "figures" / "source_data"
OUT = SRC / "Figure3_source_data.xlsx"
sheets = {
    "A_genes": ("figure3_v2_panelA_genes.csv", "Top 20 AMR-associated genes: overall, MRSA and MSSA prevalence."),
    "B_classes": ("figure3_v2_panelB_classes.csv", "Resistance classes: overall, MRSA and MSSA prevalence (non-exclusive)."),
    "C_sccmec_mec": ("figure3_v2_panelC_sccmec_mec.csv", "SCCmec type by mec determinant profile counts."),
    "D_sccmec": ("figure3_v2_panelD_sccmec.csv", "SCCmec type distribution counts."),
    "E_profiles": ("figure3_v2_panelE_profiles.csv", "Top 20 AMR profiles (20 variable genes), genome counts and top SCCmec."),
    "E_matrix": ("figure3_v2_panelE_matrix.csv", "Binary gene matrix for the top 20 AMR profiles."),
    "E_sccmec": ("figure3_v2_panelE_sccmec.csv", "SCCmec composition of the top 20 AMR profiles."),
    "E_summary": ("figure3_v2_panelE_summary.csv", "Coverage of the top 20 profiles among 384 total profiles."),
    "E_full_heatmap": ("figure3_amr_panelC_heatmap.csv", "Full 3,699-genome clustered heatmap of the 20 variable AMR genes (former v1 panel C)."),
}
readme = pd.DataFrame({"sheet": list(sheets), "file": [v[0] for v in sheets.values()],
                       "description": [v[1] for v in sheets.values()]})
with pd.ExcelWriter(OUT, engine="openpyxl") as w:
    readme.to_excel(w, sheet_name="README", index=False)
    for sheet, (fname, _) in sheets.items():
        path = SRC / fname
        if not path.exists():
            print("SKIP", path); continue
        pd.read_csv(path).to_excel(w, sheet_name=sheet[:31], index=False)
        print("wrote", sheet)
print("saved", OUT)
