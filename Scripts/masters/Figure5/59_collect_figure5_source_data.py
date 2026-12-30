#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5])); SRC = ROOT/'figures'/'source_data'
files = {
 'CC_counts':'figure5_mlst_cc_clean_counts.csv','ST_counts':'figure5_mlst_st_clean_counts.csv',
 'spa_counts':'figure5_spa_type_clean_counts.csv','typing_coverage':'figure5_typing_coverage.csv',
 'country_counts':'figure5_country_counts.csv','country_map_counts':'figure5_country_map_counts.csv',
 'annual_host':'figure5_annual_host_counts.csv','host_groups':'figure5_host_group_counts.csv'}
with pd.ExcelWriter(SRC/'Figure5_source_data.xlsx', engine='openpyxl') as w:
    pd.DataFrame({'sheet':list(files),'file':list(files.values())}).to_excel(w, sheet_name='README', index=False)
    for sh,f in files.items():
        pd.read_csv(SRC/f).to_excel(w, sheet_name=sh, index=False)
        print('wrote', sh)
