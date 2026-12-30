#!/usr/bin/env python3
"""Collect the Figure 1 panel source tables into one workbook."""
from pathlib import Path

import pandas as pd

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
SRC = ROOT / "figures" / "source_data"
OUT = SRC / "Figure1_source_data.xlsx"

sheets = {
    "A_cohort_metrics": "figure1_panelA_cohort_metrics.csv",
    "B_tip_annotations": "figure1_panelB_tip_annotations.csv",
    "C_reaction_divergence": "figure1_panelC_metabolic_divergence.csv",
    "D_reaction_D": "figure1_panelD_reaction_phylogenetic_signal.csv",
    "E_AMR_D": "figure1_panelE_amr_phylogenetic_signal.csv",
    "F_network_growth": "figure1_panelF_network_growth.csv",
    "F_group_tests": "figure1_panelF_group_tests.csv",
    "G_H1_linkage": "figure1_panelG_h1_linkage.csv",
    "H_mecA_selection": "figure1_panelH_mecA_selection_counts.csv",
    "H_H5_ST": "figure1_panelH_h5_st_counts.csv",
}
readme = pd.DataFrame({
    "sheet": list(sheets),
    "file": list(sheets.values()),
    "description": [
        "Cohort, data-layer and analysis counts in panel A.",
        "Per-genome mecA/mecC status used to colour the panel B tree tips.",
        "Corrected MRSA-vs-MSSA reaction divergence (2,410 filtered true metabolic reactions).",
        "Fritz-Purvis D for the canonical 20+20 divergent reaction panel.",
        "Fritz-Purvis D for the 54 AMR genes with >=10 carriers.",
        "Per-genome model size, predicted growth and resistance group.",
        "Mann-Whitney group tests for network size and predicted growth (unadjusted, lineage-confounded).",
        "H1 v2 marker carriage and <=50 kb mecA-proximity counts in 1,690 mecA+ genomes.",
        "H2 FEL/MEME counts.",
        "H5 MRSA with no detected blaZ counts by ST.",
    ],
})

with pd.ExcelWriter(OUT, engine="openpyxl") as writer:
    readme.to_excel(writer, sheet_name="README", index=False)
    for sheet, fname in sheets.items():
        path = SRC / fname
        if not path.exists():
            print("SKIP (missing):", path)
            continue
        pd.read_csv(path).to_excel(writer, sheet_name=sheet[:31], index=False)
        print("wrote sheet", sheet, "<-", path.name)

print("saved", OUT)
