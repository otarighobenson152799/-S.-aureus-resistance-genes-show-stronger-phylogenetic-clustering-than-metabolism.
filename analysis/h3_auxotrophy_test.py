import cobra, glob, csv
from collections import defaultdict

models = sorted(glob.glob('results/metabolic_models/*.xml'))
st = {}
with open('results/amr_presence_absence_with_st_clean.tsv') as f:
    r = csv.reader(f, delimiter='\t')
    hdr = next(r)
    for row in r:
        st[row[0]] = row[-1]

# Supplements to test
SUPPLEMENTS = ['nac','thm','rib__d','ribflv','gua','leu__l','cys__l','met__l',
               'ade','ura','gly','ala__l','arg__l','asn__l','asp__l','gln__l',
               'glu__l','his__l','ile__l','lys__l','phe__l','pro__l','ser__l',
               'thr__l','trp__l','tyr__l','val__l']

def set_medium(model):
    for rxn in model.exchanges:
        rxn.lower_bound = 0
        rxn.upper_bound = 1000
    inorganics = ['nh4','pi_e','so4','h2o','o2','co2','h_e','fe2','fe3','mg2','ca2',
                  'k_e','na1','cl_e','mn2','zn2','cu2','cobalt2','ni2','mobd','sel']
    for rxn in model.exchanges:
        rid = rxn.id.lower()
        if any(k in rid for k in inorganics):
            rxn.lower_bound = -1000
    for rxn in model.exchanges:
        if 'glc' in rxn.id.lower():
            rxn.lower_bound = -10
    for rxn in model.exchanges:
        rid = rxn.id.lower()
        if any(k in rid for k in SUPPLEMENTS):
            rxn.lower_bound = -10
    return model

auxotrophy = defaultdict(list)   # genome -> list of supplements needed

for i, mp in enumerate(models):
    try:
        m = cobra.io.read_sbml_model(mp)
        set_medium(m)
        base = m.optimize().objective_value
        if base < 0.01:
            continue
        g = mp.split('/')[-1].replace('.xml','')
        bare = '_'.join(g.split('_')[:2])

        for supp in SUPPLEMENTS:
            # Close this supplement
            for rxn in m.exchanges:
                if supp in rxn.id.lower():
                    old = rxn.lower_bound
                    rxn.lower_bound = 0
                    sol = m.optimize()
                    if sol.status != 'optimal' or sol.objective_value < 0.01:
                        auxotrophy[bare].append(supp)
                    rxn.lower_bound = old
                    break
    except Exception:
        pass
    if (i+1) % 100 == 0:
        print(f"done {i+1}/{len(models)}")

with open('results/h3_auxotrophy.tsv', 'w', newline='') as o:
    w = csv.writer(o, delimiter='\t')
    w.writerow(['genome','ST','auxotrophic_supplements'])
    for g, supps in auxotrophy.items():
        w.writerow([g, st.get(g,''), ';'.join(sorted(supps))])

print("wrote results/h3_auxotrophy.tsv")
