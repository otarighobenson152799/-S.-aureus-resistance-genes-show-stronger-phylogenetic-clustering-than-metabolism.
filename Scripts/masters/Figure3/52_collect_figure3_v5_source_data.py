#!/usr/bin/env python3
"""Collect Figure 3 v5 source tables."""
from pathlib import Path
import pandas as pd

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5])); SRC = ROOT / "figures" / "source_data"
OUT = SRC / "Figure3_source_data.xlsx"
sheets = {
    "A_acquired_genes": ("figure3_v3_panelA_acquired.csv", "Top 20 acquired AMR genes."),
    "B_acquired_classes": ("figure3_v3_panelB_class_acquired.csv", "Acquired AMR-associated class annotations."),
    "C_sccmec_cc_counts": ("figure3_v3_panelC_sccmec_cc_counts.csv", "SCCmec x major CC raw counts."),
    "C_sccmec_cc_pct": ("figure3_v3_panelC_sccmec_cc_pct.csv", "SCCmec x major CC row percentages."),
    "C_prevalence": ("figure3_v4_panelC_prevalence.csv", "SCCmec-assigned / total genomes per major CC."),
    "D_profiles": ("figure3_v5_panelD_profiles.csv", "Top 20 non-mec AMR profiles."),
    "D_matrix": ("figure3_v5_panelD_matrix.csv", "Binary gene matrix for the top 20 profiles."),
    "D_sccmec": ("figure3_v5_panelD_sccmec.csv", "SCCmec composition (C-aligned categories; top seven + Not assigned + Other)."),
    "D_summary": ("figure3_v5_panelD_summary.csv", "Coverage of the top 20 profiles."),
    "S6_mh": ("figure3_v4_panelS6_mh.csv", "CC-stratified acquired-AMR associations (mecA/mecC excluded)."),
    "S7_diversity": ("figure3_v4_panelS7_diversity.csv", "SCCmec diversity per major CC."),
    "S8_burden": ("figure3_v4_panelS8_burden.csv", "Acquired AMR burden per CC-assigned genome."),
    "S8_burden_stats": ("figure3_v4_panelS8_burden_stats.csv", "Raw and CC-adjusted burden statistics."),
    "AMR_classification": ("figure3_v4_amr_gene_classification.csv", "All 73 genes: widespread/intrinsic, regulatory, acquired."),
    "S5_excluded": ("figure3_v3_panelS5_excluded.csv", "Widespread/intrinsic and regulatory determinants excluded from A/B."),
    "S4_crosscheck": ("figure3_amr_panelD_sccmec_profile_crosscheck.csv", "SCCmec x mec determinant cross-tab (S4)."),
    "S4_sccmec": ("figure3_amr_panelD_sccmec_counts.csv", "Full SCCmec distribution (S4)."),
    "E_full_heatmap": ("figure3_amr_panelC_heatmap.csv", "Full 3,699-genome heatmap of 20 variable AMR genes."),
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
