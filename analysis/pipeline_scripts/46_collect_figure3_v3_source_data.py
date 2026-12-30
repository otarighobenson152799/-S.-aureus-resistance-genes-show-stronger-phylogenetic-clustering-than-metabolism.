#!/usr/bin/env python3
"""Collect Figure 3 v3 source tables into one workbook."""
from pathlib import Path
import pandas as pd

ROOT = Path("/home/benson/Documents/s_aureus_large_scale"); SRC = ROOT / "figures" / "source_data"
OUT = SRC / "Figure3_source_data.xlsx"
sheets = {
    "A_acquired_genes": ("figure3_v3_panelA_acquired.csv", "Top 20 acquired AMR genes: overall, MRSA, MSSA."),
    "B_acquired_classes": ("figure3_v3_panelB_class_acquired.csv", "Acquired AMR-associated class annotations (non-exclusive)."),
    "C_sccmec_cc_counts": ("figure3_v3_panelC_sccmec_cc_counts.csv", "SCCmec x major CC raw counts."),
    "C_sccmec_cc_pct": ("figure3_v3_panelC_sccmec_cc_pct.csv", "SCCmec x major CC row percentages."),
    "C_cc_counts": ("figure3_v3_panelC_cc_counts.csv", "SCCmec-assigned genome count per major CC."),
    "D_profiles": ("figure3_v3_panelD_profiles.csv", "Top 20 AMR profiles with genome counts and MRSA/MSSA."),
    "D_matrix": ("figure3_v3_panelD_matrix.csv", "Binary gene matrix for the top 20 AMR profiles."),
    "D_sccmec": ("figure3_v3_panelD_sccmec.csv", "SCCmec composition of the top 20 AMR profiles."),
    "D_summary": ("figure3_v3_panelD_summary.csv", "Coverage of the top 20 profiles."),
    "S6_mh": ("figure3_v3_panelS6_mh.csv", "CC-stratified MRSA/MSSA associations of acquired AMR genes."),
    "S5_excluded": ("figure3_v3_panelS5_excluded.csv", "Widespread/intrinsic and regulatory determinants excluded from A/B."),
    "S4_crosscheck": ("figure3_amr_panelD_sccmec_profile_crosscheck.csv", "SCCmec x mec determinant cross-tab (S4)."),
    "S4_sccmec": ("figure3_amr_panelD_sccmec_counts.csv", "Full SCCmec distribution (S4)."),
    "E_full_heatmap": ("figure3_amr_panelC_heatmap.csv", "Full 3,699-genome clustered heatmap of 20 variable AMR genes."),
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
