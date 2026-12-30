#!/usr/bin/env python3
"""Collect Figure 3 AMR/SCCmec source tables into one workbook."""
from pathlib import Path
import pandas as pd

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
SRC = ROOT / "figures" / "source_data"
OUT = SRC / "Figure3_source_data.xlsx"
sheets = {
    "A_top20": ("figure3_amr_panelA_gene_prevalence.csv", "Top 20 AMR-associated genes in Panel A."),
    "A_all_genes": ("figure2_v2_gene_prevalence.csv", "All 73 AMR-associated genes in the 3,699-genome AMR matrix."),
    "B_classes": ("figure3_amr_panelB_class_prevalence.csv", "AMRFinderPlus resistance-class annotations (non-exclusive)."),
    "C_heatmap": ("figure3_amr_panelC_heatmap.csv", "Clustered presence/absence of 20 variable AMR genes (3,699 genomes)."),
    "D_mec_profiles": ("figure3_amr_panelD_mec_profiles.csv", "Mutually exclusive methicillin-resistance determinant profiles."),
    "D_sccmec": ("figure3_amr_panelD_sccmec_counts.csv", "SCCmec classification counts."),
    "D_crosscheck": ("figure3_amr_panelD_sccmec_profile_crosscheck.csv", "SCCmec type by mec profile."),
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
