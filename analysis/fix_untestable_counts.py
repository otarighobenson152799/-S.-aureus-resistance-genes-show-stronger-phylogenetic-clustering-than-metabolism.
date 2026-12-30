import pandas as pd, os
R = 'results'
tested = pd.read_csv(f'{R}/h4_fritz_purvis_D_reactions_486.tsv', sep='\t')
rcol = 'reaction' if 'reaction' in tested.columns else tested.columns[0]
done = set(tested[rcol].astype(str))

lst = None
for c in [f'{R}/rx486_list.txt', '/tmp/rx486.sorted.txt']:
    if os.path.exists(c):
        lst = [l.strip() for l in open(c) if l.strip()]; src = c; break
if lst is None:
    a = pd.read_csv(f'{R}/metabolic_CC_adjusted_association.tsv', sep='\t')
    lst = a.loc[a['direction'].isin(['MRSA-enriched','MSSA-enriched']), 'reaction'].astype(str).tolist()
    src = 'metabolic_CC_adjusted_association.tsv'
print(f'486 list from {src}: {len(lst)} | tested: {len(done)}')

missing = [r for r in lst if r not in done]
print(f'missing (untestable): {len(missing)}')

mat = pd.read_csv(f'{R}/reaction_presence_absence.tsv', sep='\t', index_col=0)
cols = set(mat.columns)
def resolve(r):
    for k in (r, 'meta_R_'+r, r.replace('meta_R_','')):
        if k in cols: return k
    return None

rows = []
for r in missing:
    k = resolve(r)
    n = int((mat[k] == 1).sum()) if k else -1
    rows.append({'reaction': r, 'n_pos': n, 'n_tips': len(mat),
                 'reason': 'n_pos<10' if 0 <= n < 10 else 'CHECK'})
out = pd.DataFrame(rows)
out.to_csv(f'{R}/h4_untestable_reactions_486.txt', sep='\t', index=False)
print(out.to_string(index=False))
print('\ncounts in list order:', out.n_pos.tolist())
print('expected            : [7, 4, 7, 1, 1, 4, 2, 7, 6, 1]')
