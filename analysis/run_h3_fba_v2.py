import cobra, glob, csv

models = sorted(glob.glob('results/metabolic_models/*.xml'))
print("models:", len(models))

st = {}
with open('results/amr_presence_absence_with_st_clean.tsv') as f:
    r = csv.reader(f, delimiter='\t')
    hdr = next(r)
    for row in r:
        st[row[0]] = row[-1]

def set_medium(model):
    """Minimal medium: glucose + inorganic salts."""
    for rxn in model.exchanges:
        rxn.lower_bound = 0
        rxn.upper_bound = 1000
    for rxn in model.exchanges:
        rid = rxn.id.lower()
        if any(k in rid for k in ['nh4','pi_e','so4','h2o','o2','co2','h_e','fe','mg','ca','k_e','na','cl']):
            rxn.lower_bound = -1000
    # Open glucose — EX_glc__D_e is the standard CarveMe ID
    opened = False
    for rxn in model.exchanges:
        rid = rxn.id.lower()
        if 'glc' in rid:
            rxn.lower_bound = -10
            opened = True
    return model, opened

results = []
n_opened = 0
for i, mp in enumerate(models):
    try:
        m = cobra.io.read_sbml_model(mp)
        m, opened = set_medium(m)
        if opened: n_opened += 1
        sol = m.optimize()
        g = mp.split('/')[-1].replace('.xml','')
        bare = '_'.join(g.split('_')[:2])
        results.append({
            'genome': bare, 'ST': st.get(bare, ''),
            'growth': sol.objective_value if sol.status == 'optimal' else 0,
            'status': sol.status, 'n_reactions': len(m.reactions),
            'glucose_opened': opened,
        })
    except Exception as e:
        print("ERR", mp, e)
    if (i+1) % 100 == 0:
        print(f"done {i+1}/{len(models)} glucose_opened={n_opened}")

with open('results/h3_fba_growth_v2.tsv', 'w', newline='') as o:
    w = csv.DictWriter(o, fieldnames=['genome','ST','growth','status','n_reactions','glucose_opened'], delimiter='\t')
    w.writeheader()
    w.writerows(results)

print(f"wrote results/h3_fba_growth_v2.tsv  (glucose opened in {n_opened}/{len(models)})")
