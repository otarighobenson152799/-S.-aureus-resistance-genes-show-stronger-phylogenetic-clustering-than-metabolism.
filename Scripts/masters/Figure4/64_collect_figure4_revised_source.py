#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
ROOT=Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5])); SRC=ROOT/'figures'/'source_data'
sheets={
 'A_H4_AMR':'figure4_panelA_h4_amr.csv',
 'B_H4_metabolic':'figure4_panelB_h4_metabolic.csv',
 'C_tree_annotations':'figure4_tree_annotations.csv',
 'S9_H2_sites':'figure4_panelC_h2_sites.csv',
 'S9_H2_summary':'figure4_panelC_h2_summary.csv',
 'S10_H1_linkage':'figure4_panelD_h1_linkage.csv',
 'S11_H5_genomes':'figure4_panelE_h5_genomes.csv',
 'S11_H5_summary':'figure4_panelE_h5_summary.csv',
}
with pd.ExcelWriter(SRC/'Figure4_source_data.xlsx',engine='openpyxl') as w:
    pd.DataFrame({'sheet':list(sheets),'file':list(sheets.values())}).to_excel(w,sheet_name='README',index=False)
    for sh,f in sheets.items():
        pd.read_csv(SRC/f).to_excel(w,sheet_name=sh,index=False)
        print('wrote',sh)
