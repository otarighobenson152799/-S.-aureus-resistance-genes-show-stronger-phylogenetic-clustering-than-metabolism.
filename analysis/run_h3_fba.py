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
    """Defined minimal medium: glucose + inorganic salts."""
    for rxn in model.exchanges:
        rxn.lower_bound = 0
        rxn.upper_bound = 1000
    for rxn in model.exchanges:
        rid = rxn.id.lower()
        if any(k in rid for k in ['nh4','pi','so4','h2o','o2','co2','h_e','fe','mg','ca','k','na','cl']):
            rxn.lower_bound = -1000
    for rxn in model.exchanges:
        if 'glc' in rxn.id.lower():
            rxn.lower_bound = -10
    return model

results = []
for i, mp in enumerate(models):
    try:
        m = cobra.io.read_sbml_model(mp)
        set_medium(m)
        sol = m.optimize()
        g = mp.split('/')[-1].replace('.xml','')
        bare = '_'.join(g.split('_')[:2])
        results.append({
            'genome': bare,
            'ST': st.get(bare, ''),
            'growth': sol.objective_value if sol.status == 'optimal' else 0,
            'status': sol.status,
            'n_reactions': len(m.reactions),
        })
    except Exception as e:
        print("ERR", mp, e)
    if (i+1) % 100 == 0:
        print(f"done {i+1}/{len(models)}")

with open('results/h3_fba_growth.tsv', 'w', newline='') as o:
    w = csv.DictWriter(o, fieldnames=['genome','ST','growth','status','n_reactions'], delimiter='\t')
    w.writeheader()
    w.writerows(results)

print("wrote results/h3_fba_growth.tsv")
