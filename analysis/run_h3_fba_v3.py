import cobra, glob, csv

models = sorted(glob.glob('results/metabolic_models/*.xml'))
print("models:", len(models))

st = {}
with open('results/amr_presence_absence_with_st_clean.tsv') as f:
    r = csv.reader(f, delimiter='\t')
    hdr = next(r)
    for row in r:
        st[row[0]] = row[-1]

def set_saureus_medium(model):
    """Chemically defined S. aureus medium — glucose + inorganic salts + essential organics."""
    for rxn in model.exchanges:
        rxn.lower_bound = 0
        rxn.upper_bound = 1000

    # Inorganic salts — open all
    inorganics = ['nh4','pi_e','so4','h2o','o2','co2','h_e','fe2','fe3','mg2','ca2',
                  'k_e','na1','cl_e','mn2','zn2','cu2','cobalt2','ni2','mobd','sel']
    for rxn in model.exchanges:
        rid = rxn.id.lower()
        if any(k in rid for k in inorganics):
            rxn.lower_bound = -1000

    # Carbon source — glucose
    for rxn in model.exchanges:
        if 'glc' in rxn.id.lower():
            rxn.lower_bound = -10

    # Essential organic supplements for S. aureus
    organics = ['nac','thm','rib__d','ribflv','gua','leu__l','cys__l','met__l',
                'ade','ura','gly','ala__l','arg__l','asn__l','asp__l','gln__l',
                'glu__l','his__l','ile__l','lys__l','phe__l','pro__l','ser__l',
                'thr__l','trp__l','tyr__l','val__l','lipoate','pheme','fol',
                'btn','pnto__r','pydx','pydxn','nac','thm']
    for rxn in model.exchanges:
        rid = rxn.id.lower()
        if any(k in rid for k in organics):
            rxn.lower_bound = -10

    return model

results = []
for i, mp in enumerate(models):
    try:
        m = cobra.io.read_sbml_model(mp)
        set_saureus_medium(m)
        sol = m.optimize()
        g = mp.split('/')[-1].replace('.xml','')
        bare = '_'.join(g.split('_')[:2])
        results.append({
            'genome': bare, 'ST': st.get(bare, ''),
            'growth': sol.objective_value if sol.status == 'optimal' else 0,
            'status': sol.status, 'n_reactions': len(m.reactions),
        })
    except Exception as e:
        print("ERR", mp, e)
    if (i+1) % 100 == 0:
        print(f"done {i+1}/{len(models)}")

with open('results/h3_fba_growth_v3.tsv', 'w', newline='') as o:
    w = csv.DictWriter(o, fieldnames=['genome','ST','growth','status','n_reactions'], delimiter='\t')
    w.writeheader()
    w.writerows(results)

print("wrote results/h3_fba_growth_v3.tsv")
