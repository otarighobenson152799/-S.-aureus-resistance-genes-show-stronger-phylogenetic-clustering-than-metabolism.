#!/usr/bin/env python3
"""Canonical Figure 4 panels A/B: 1,000-perm D, CC-adjusted reactions.
Supersedes 54_prepare_figure4_evolutionary.py (which used 100-perm AMR + 40 unadjusted reactions)."""
from pathlib import Path
import pandas as pd, numpy as np

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
RES, SRC = ROOT/'results', ROOT/'figures'/'source_data'
NP = 1000

oldA = pd.read_csv(SRC/'figure4_panelA_h4_amr.csv')
oldB = pd.read_csv(SRC/'figure4_panelB_h4_metabolic.csv')
cls  = pd.read_csv(RES/'h4_fritz_purvis_D_amr_classified.tsv', sep='\t')
print("panelA cols:", list(oldA.columns))
print("panelB cols:", list(oldB.columns))
print("\nsignal vocabulary learned from old classified file:")
print(cls.groupby('signal').D.agg(['count','min','max']).to_string())

# recover the 3 band labels in ascending-D order (confirmed: D<0, 0-0.5, >=0.5)
labels = cls.groupby('signal').D.min().sort_values().index.tolist()
if len(labels) != 3:
    labels = ['clumped','intermediate','weak']
    print("  ! unexpected vocabulary, using", labels)
band = lambda s: pd.cut(s, [-np.inf,0,0.5,np.inf], right=False, labels=labels)

def align(df, cols, tag):
    missing = [c for c in cols if c not in df.columns]
    for c in missing: df[c] = np.nan
    if missing: print(f"  {tag}: filled NA for unavailable cols -> {missing}")
    return df[cols]

# ---------- Panel A: 52 testable AMR genes @ 1000 perm ----------
a = pd.read_csv(RES/'h4_amr_1000_canonical.tsv', sep='\t')
a['signal'] = band(a.D)
a['prevalence_pct'] = a.n_pos/3699*100
a[['gene','D','p_random','p_brownian','n_tips','n_pos','signal']].to_csv(
    RES/'h4_fritz_purvis_D_amr_classified_1000.tsv', sep='\t', index=False)
newA = align(a.copy(), list(oldA.columns), 'panelA')
newA.to_csv(SRC/'figure4_panelA_h4_amr_NEW.csv', index=False)
print(f"\nPanel A: {len(newA)} genes | median D={a.D.median():.3f} | bands={a.signal.value_counts().to_dict()}")

# ---------- Panel B: 486 CC-adjusted reactions (476 testable) ----------
cc = pd.read_csv(RES/'metabolic_CC_adjusted_association.tsv', sep='\t')
print("\nCC assoc cols:", list(cc.columns))
sel = cc[cc['direction'].isin(['MRSA-enriched','MSSA-enriched'])].copy()
d   = pd.read_csv(RES/'h4_fritz_purvis_D_reactions_486.tsv', sep='\t')

nm = pd.read_csv(RES/'reaction_names_from_models.tsv', sep='\t')
rid = next(c for c in nm.columns if c.lower() in ('reaction','reaction_id','id'))
nmc = next(c for c in nm.columns if 'name' in c.lower())
nm = nm[[rid,nmc]].rename(columns={rid:'reaction', nmc:'reaction_name'})

b = sel.merge(d, on='reaction', how='left').merge(nm, on='reaction', how='left')
b['reaction_name'] = b['reaction_name'].fillna(b['reaction'].str.replace('^meta_R_','',regex=True))
b['signal'] = band(b.D)
b['brownian_compatible'] = np.where(b.D.isna(), 'untestable',
                            np.where(b.p_brownian > 0.05, 'Brownian-compatible','Departs'))
b['testable'] = b.D.notna()
b = b.sort_values('D', na_position='last').reset_index(drop=True)
b['panel_rank'] = np.arange(1, len(b)+1)

newB = align(b.copy(), list(oldB.columns), 'panelB')
newB.to_csv(SRC/'figure4_panelB_h4_metabolic_NEW.csv', index=False)
b.to_csv(RES/'figure4_panelB_cc486_1000perm_full.tsv', sep='\t', index=False)

print(f"\nPanel B: {len(b)} selected | testable={int(b.testable.sum())} | untestable={int((~b.testable).sum())}")
print("  bands:", b.signal.value_counts(dropna=False).to_dict())
print("  brownian_compatible:", b.brownian_compatible.value_counts().to_dict())
print("  direction:", b.direction.value_counts().to_dict())
print(f"  median D={b.D.median():.3f}  D<0.5={int((b.D<0.5).sum())}/{int(b.testable.sum())}")
print("\n✓ wrote _NEW.csv files (nothing overwritten yet)")
