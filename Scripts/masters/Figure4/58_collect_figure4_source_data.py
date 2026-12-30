#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5])); SRC = ROOT/'figures'/'source_data'; RES = ROOT/'results'
h5 = pd.read_csv(RES/'degraded_mrsa_H5_final.tsv', sep='\t')
h1 = pd.read_csv(RES/'h1_linkage_50kb_genomes.tsv', sep='\t')
linked = set(h1.loc[h1.any_linked.astype(str).isin(['1','1.0','True','true']), 'genome'].astype(str))
h5['H1_linked'] = h5.genome.astype(str).isin(linked).astype(int)
h5.to_csv(SRC/'figure4_panelE_h5_genomes.csv', index=False)
pd.DataFrame({'H5':len(h5),'H5_H1_v2_overlap':int(h5.H1_linked.sum()),
              'H5_ccrA4_or_integrase_like':int((h5.ccr_type=='ccrA4/integrase').sum())}, index=[0]).to_csv(SRC/'figure4_panelE_h5_summary.csv', index=False)
sheets = {
 'H4_AMR': 'figure4_panelA_h4_amr.csv',
 'H4_metabolic': 'figure4_panelB_h4_metabolic.csv',
 'H2_sites': 'figure4_panelC_h2_sites.csv',
 'H2_summary': 'figure4_panelC_h2_summary.csv',
 'H1_linkage': 'figure4_panelD_h1_linkage.csv',
 'H5_ST': 'figure4_panelE_h5_st.csv',
 'H5_genomes': 'figure4_panelE_h5_genomes.csv',
 'H5_summary': 'figure4_panelE_h5_summary.csv',
}
with pd.ExcelWriter(SRC/'Figure4_source_data.xlsx', engine='openpyxl') as w:
    pd.DataFrame({'sheet':list(sheets),'file':list(sheets.values())}).to_excel(w, sheet_name='README', index=False)
    for sh,f in sheets.items():
        pd.read_csv(SRC/f).to_excel(w, sheet_name=sh, index=False)
        print('wrote', sh)
