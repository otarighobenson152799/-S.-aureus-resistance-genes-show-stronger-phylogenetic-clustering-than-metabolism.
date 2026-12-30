import csv
from collections import defaultdict

ARCH = 'results/sccmec_automated/03_architecture/sccmec_associated_features.tsv'

# 1. Genomes with IS431 (J-region proxy) or ccrC/mecC/ccrA
is431 = set()
ccrc = set()
mecc = set()
ccra = set()
with open(ARCH) as f:
    r = csv.DictReader(f, delimiter='\t')
    for row in r:
        g = row['genome']
        mt = (row.get('matched_terms') or '').lower()
        if 'is431' in mt: is431.add(g)
        if 'ccrc' in mt: ccrc.add(g)
        if 'mecc' in mt: mecc.add(g)
        if 'ccra' in mt: ccra.add(g)

print(f"IS431+ genomes: {len(is431)}")
print(f"ccrC+ genomes: {len(ccrc)}")
print(f"mecC+ genomes: {len(mecc)}")
print(f"ccrA+ genomes: {len(ccra)}")

# 2. Load AMR matrix
amr = {}
with open('results/amrfinder_presence_absence_qc3699_bare.tsv') as f:
    r = csv.reader(f, delimiter='\t')
    hdr = next(r)
    for row in r:
        amr[row[0]] = dict(zip(hdr[1:], row[1:]))

# 3. Co-selection marker gene sets
marker_sets = {
    'Tn554 (ermA / aad9)':        ['ermA', 'erm(A)', 'aad9', 'ant(9)-Ia'],
    'pUB110 (ant(4\u2032) / aadD)': ["ant(4')-Ib", "ant(4')-Ia", 'aadD', 'aadD1'],
    'pT181 (tetK / tet(L))':      ['tetK', 'tet(L)', 'tetA'],
    'Tn4001 (aacA-aphD)':         ['aacA-aphD', "aac(6')-Ie/aph(2'')-Ia"],
    'arsenic (arsC/arsB/arsR)':   ['arsC', 'arsB', 'arsR'],
}

print("\nAMR matrix has these symbols (check):")
for k, genes in marker_sets.items():
    present = [g for g in genes if g in hdr]
    print(f"  {k}: {present}")

# 4. Cross-tabulate: among IS431+ / ccrC+ / mecC+ / ccrA+ genomes, how many carry each marker set?
print("\nCo-selection marker carriage in J-region-defined subsets:")
for label, subset in [('IS431+', is431), ('ccrC+', ccrc), ('mecC+', mecc), ('ccrA+', ccra)]:
    print(f"\n--- {label} ({len(subset)} genomes) ---")
    for k, genes in marker_sets.items():
        gene = next((g for g in genes if g in hdr), None)
        if gene is None:
            print(f"  {k:30s}: no AMR symbol in matrix")
            continue
        n = sum(1 for g in subset if amr.get(g, {}).get(gene) == '1')
        pct = 100.0 * n / len(subset) if subset else 0
        print(f"  {k:30s}: {n:5d} / {len(subset)}  ({pct:.1f}%)")
