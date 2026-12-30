#!/usr/bin/env python3
"""Collect Figure 2 panel source tables into one workbook."""
from pathlib import Path
import pandas as pd

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
SRC = ROOT / "figures" / "source_data"
OUT = SRC / "Figure2_source_data.xlsx"

sheets = {
    "A_divergence": "figure2_panelA_divergence.csv",
    "B_top40": "figure2_panelB_top40.csv",
    "C_cc_heatmap": "figure2_panelC_cc_heatmap.csv",
    "D_mecc": "figure2_panelD_mecc.csv",
    "EF_network_growth": "figure2_panelEF_network_growth.csv",
    "EF_stats": "figure2_panelEF_stats.csv",
}
description = [
    "Filtered reaction divergence table (2,410 reactions; 3,225 tested).",
    "Selected top 40 reactions (20 MRSA / 20 MSSA) with full names; the figure shows top 10 each.",
    "Prevalence of the top 10 MRSA and top 10 MSSA reactions across CC groups.",
    "MecC vs mecA top reactions (top 8 each; exploratory n=9).",
    "Per-genome reaction count and predicted growth (glucose and lactate).",
    "Mann-Whitney group tests for reaction count and predicted growth (unadjusted).",
]
readme = pd.DataFrame({"sheet": list(sheets), "file": list(sheets.values()),
                       "description": description})

with pd.ExcelWriter(OUT, engine="openpyxl") as writer:
    readme.to_excel(writer, sheet_name="README", index=False)
    for sheet, fname in sheets.items():
        path = SRC / fname
        if not path.exists():
            print("SKIP", path)
            continue
        pd.read_csv(path).to_excel(writer, sheet_name=sheet[:31], index=False)
        print("wrote", sheet, "<-", fname)
print("saved", OUT)
