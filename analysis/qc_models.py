import glob, os, csv
from multiprocessing import Pool

def qc(p):
    b = os.path.basename(p)[:-4]
    try:
        from reframed import load_cbmodel, FBA
        m = load_cbmodel(p)
        nr, nm, ng = len(m.reactions), len(m.metabolites), len(m.genes)
        try:
            g = getattr(FBA(m), "fobj", None)
        except Exception:
            g = None
        return [b, nr, nm, ng, g]
    except Exception:
        return [b, None, None, None, None]

if __name__ == "__main__":
    files = sorted(glob.glob("results/metabolic_models/*.xml"))
    with Pool(8) as pool:
        rows = pool.map(qc, files, chunksize=8)
    with open("results/metabolic_model_qc.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["genome","n_reactions","n_metabolites","n_genes","biomass_LB"])
        w.writerows(rows)
    ok = sum(1 for r in rows if r[4] is not None and r[4] > 0)
    print(f"models: {len(rows)}  growing on LB: {ok}  zero/failed: {len(rows)-ok}")
