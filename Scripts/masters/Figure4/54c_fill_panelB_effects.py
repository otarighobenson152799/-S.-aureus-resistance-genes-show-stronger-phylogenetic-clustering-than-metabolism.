#!/usr/bin/env python3
"""Populate panel B effect-size + count columns that 54b left NaN."""
from pathlib import Path
import pandas as pd, numpy as np, re

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
RES, SRC = ROOT/'results', ROOT/'figures'/'source_data'
bare = lambda s: re.sub(r'^((GC[AF]_\d+\.\d+)).*', r'\1', str(s))

cc = pd.read_csv(RES/'metabolic_CC_adjusted_association.tsv', sep='\t')
print("CC association columns:", list(cc.columns))
sel = cc[cc.direction.isin(['MRSA-enriched','MSSA-enriched'])].copy()

full = pd.read_csv(RES/'figure4_panelB_cc486_1000perm_full.tsv', sep='\t')
b = full.merge(sel, on='reaction', how='left', suffixes=('', '_cc'))

def pick(df, cands):
    for c in cands:
        if c in df.columns: return c
    return None
orC = pick(b, ['OR_MH','OR_adjusted','OR_cc','odds_ratio_cc','OR_CMH','OR','CMH_OR'])
pC  = pick(b, ['p_CMH','p_cc','p_value_cc','p_CMH_raw','p'])
qC  = pick(b, ['q','q_value','p_adjusted_cc','FDR','p_adj','q_cc'])
print(f"mapped: OR<-{orC}  p<-{pC}  q<-{qC}")

if orC: b['odds_ratio']  = b[orC]
if pC:  b['p_value']     = b[pC]
if qC:  b['p_adjusted']  = b[qC]
b['is_metabolic'] = True
b['n_neg'] = b.n_tips - b.n_pos

# descriptive (unadjusted) 2x2 counts + prevalences from the reaction matrix
rxn = pd.read_csv(RES/'reaction_presence_absence.tsv', sep='\t', index_col=0)
rxn.index = [bare(x) for x in rxn.index]; rxn = rxn[~rxn.index.duplicated()]
amr = pd.read_csv(RES/'amrfinder_presence_absence_qc3699_bare.tsv', sep='\t', index_col=0)
common = rxn.index.intersection(amr.index)
R = rxn.loc[common]; mrsa = (amr.loc[common,'mecA'].values == 1)
cols = [r for r in b.reaction if r in R.columns]
M = R[cols].values.astype(int)
b = b.set_index('reaction')
b.loc[cols,'MRSA_present'] = M[mrsa].sum(0);  b.loc[cols,'MRSA_absent'] = (M[mrsa]==0).sum(0)
b.loc[cols,'MSSA_present'] = M[~mrsa].sum(0); b.loc[cols,'MSSA_absent'] = (M[~mrsa]==0).sum(0)
b = b.reset_index()
b['MRSA_prevalence'] = b.MRSA_present/(b.MRSA_present+b.MRSA_absent)
b['MSSA_prevalence'] = b.MSSA_present/(b.MSSA_present+b.MSSA_absent)
b['diff_pct'] = (b.MRSA_prevalence - b.MSSA_prevalence)*100

oldB = pd.read_csv(SRC/'_backup_pre1000perm/figure4_panelB_h4_metabolic.csv')
for c in oldB.columns:
    if c not in b.columns: b[c] = np.nan
b = b[oldB.columns]
b.to_csv(SRC/'figure4_panelB_h4_metabolic.csv', index=False)
b.dropna(subset=['D']).to_csv(RES/'figure4_panelB_cc486_1000perm_full.tsv', sep='\t', index=False)

na = b.isna().sum(); na = na[na>0]
print("\nremaining NaNs:", na.to_dict())
print("odds_ratio non-NA:", int(b.odds_ratio.notna().sum()), " p_adjusted non-NA:", int(b.p_adjusted.notna().sum()))
