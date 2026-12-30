#!/usr/bin/env python3
from pathlib import Path
import pandas as pd, numpy as np, re
ROOT=Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5])); RES=ROOT/'results'; SRC=ROOT/'figures'/'source_data'
bare=lambda s: re.sub(r'^((GC[AF]_\d+\.\d+)).*',r'\1',str(s))

cc=pd.read_csv(RES/'metabolic_CC_adjusted_association.tsv',sep='\t')
sel=cc[cc.direction.isin(['MRSA-enriched','MSSA-enriched'])].copy()
print("CC cols:",list(cc.columns)); print("selected:",len(sel))

d=pd.read_csv(RES/'h4_fritz_purvis_D_reactions_486.tsv',sep='\t')
nm=pd.read_csv(RES/'reaction_names_from_models.tsv',sep='\t')
rid=next(c for c in nm.columns if c.lower() in ('reaction','reaction_id','id'))
nmc=next(c for c in nm.columns if 'name' in c.lower())
b=(sel.merge(d,on='reaction',how='left')
      .merge(nm[[rid,nmc]].rename(columns={rid:'reaction',nmc:'reaction_name'}),on='reaction',how='left'))
assert len(b)==486, f"expected 486, got {len(b)}"
b['testable']=b.D.notna()
b['reaction_name']=b['reaction_name'].fillna(b.reaction.str.replace('^meta_R_','',regex=True))

def pick(df,c): 
    for x in c:
        if x in df.columns: return x
orC=pick(b,['OR_MH','OR_adjusted','OR_cc','odds_ratio_cc','OR_CMH','OR']); pC=pick(b,['p_CMH','p_cc','p_value_cc','p']); qC=pick(b,['q','q_value','p_adjusted_cc','FDR','p_adj'])
print(f"mapped OR<-{orC} p<-{pC} q<-{qC}")
if orC: b['odds_ratio']=b[orC]
if pC:  b['p_value']=b[pC]
if qC:  b['p_adjusted']=b[qC]
b['is_metabolic']=True

# descriptive counts for ALL 486 from the matrix (no NaN)
rxn=pd.read_csv(RES/'reaction_presence_absence.tsv',sep='\t',index_col=0)
rxn.index=[bare(x) for x in rxn.index]; rxn=rxn[~rxn.index.duplicated()]
amr=pd.read_csv(RES/'amrfinder_presence_absence_qc3699_bare.tsv',sep='\t',index_col=0)
com=rxn.index.intersection(amr.index); R=rxn.loc[com]; mr=(amr.loc[com,'mecA'].values==1)
cols=[r for r in b.reaction if r in R.columns]; M=R[cols].values.astype(int)
b=b.set_index('reaction')
b.loc[cols,'MRSA_present']=M[mr].sum(0);  b.loc[cols,'MRSA_absent']=(M[mr]==0).sum(0)
b.loc[cols,'MSSA_present']=M[~mr].sum(0); b.loc[cols,'MSSA_absent']=(M[~mr]==0).sum(0)
b.loc[cols,'n_pos']=M.sum(0);             b.loc[cols,'n_neg']=(M==0).sum(0)
b=b.reset_index()
b['MRSA_prevalence']=b.MRSA_present/(b.MRSA_present+b.MRSA_absent)
b['MSSA_prevalence']=b.MSSA_present/(b.MSSA_present+b.MSSA_absent)
b['diff_pct']=(b.MRSA_prevalence-b.MSSA_prevalence)*100
b['signal']=pd.cut(b.D,[-np.inf,0,0.5,np.inf],right=False,labels=['clumped','near-Brownian','weak'])
b['brownian_compatible']=np.where(b.D.isna(),'untestable',np.where(b.p_brownian>0.05,'Brownian-compatible','Departs'))
b=b.sort_values('D',na_position='last').reset_index(drop=True); b['panel_rank']=np.arange(1,len(b)+1)

oldB=pd.read_csv(SRC/'_backup_pre1000perm/figure4_panelB_h4_metabolic.csv')
for c in oldB.columns:
    if c not in b.columns: b[c]=np.nan
out=b[oldB.columns]; out.to_csv(SRC/'figure4_panelB_h4_metabolic.csv',index=False)
b.to_csv(RES/'figure4_panelB_cc486_1000perm_full.tsv',sep='\t',index=False)   # 486 rows, testable flag kept

na=out.isna().sum(); na=na[na>0]
print("rows written:",len(out),"| testable:",int(b.testable.sum()))
print("remaining NaNs:",na.to_dict())
