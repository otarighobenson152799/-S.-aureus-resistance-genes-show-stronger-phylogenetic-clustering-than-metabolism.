import csv
from collections import defaultdict, Counter

ARCH = 'results/sccmec_automated/03_architecture/sccmec_associated_features.tsv'

# Load architecture features
features = defaultdict(list)   # genome -> list of (feature_type, gene, product, matched_terms)
with open(ARCH) as f:
    r = csv.DictReader(f, delimiter='\t')
    print("columns:", r.fieldnames)
    for row in r:
        g = row['genome']
        features[g].append((row.get('feature_type',''),
                            row.get('gene',''),
                            row.get('product',''),
                            row.get('matched_terms','')))

print("genomes with architecture features:", len(features))

# Count feature types
ft = Counter()
for g, rows in features.items():
    for r in rows:
        ft[r[0]] += 1
print("feature types:", ft.most_common(10))

# Count matched_terms
mt = Counter()
for g, rows in features.items():
    for r in rows:
        if r[3]:
            mt[r[3]] += 1
print("top matched_terms:", mt.most_common(20))

# Load AMR matrix
amr = {}
with open('results/amrfinder_presence_absence_qc3699_bare.tsv') as f:
    r = csv.reader(f, delimiter='\t')
    hdr = next(r)
    for row in r:
        amr[row[0]] = dict(zip(hdr[1:], row[1:]))

# J-region element -> AMR marker genes
element_markers = {
    'Tn554':  ['ermA', 'erm(A)', 'aad9', 'ant(9)-Ia'],
    'pUB110': ["ant(4')-Ib", "ant(4')-Ia", 'aadD', 'aadD1'],
    'pT181':  ['tetK', 'tet(L)', 'tetA'],
    'Tn4001': ['aacA-aphD', "aac(6')-Ie/aph(2'')-Ia"],
}

# For each element, find genomes carrying it in matched_terms, then count AMR marker carriage
for element, markers in element_markers.items():
    pos = set()
    for g, rows in features.items():
        for r in rows:
            if element.lower() in (r[3] + ' ' + r[1] + ' ' + r[2]).lower():
                pos.add(g)
    if not pos:
        print(f"\n{element}: 0 genomes with this term in architecture features")
        continue
    print(f"\n{element}: {len(pos)} genomes in architecture")
    for m in markers:
        if m in hdr:
            n = sum(1 for g in pos if amr.get(g, {}).get(m) == '1')
            pct = 100.0 * n / len(pos)
            print(f"   {m:25s}: {n:5d} / {len(pos)}  ({pct:.1f}%)")
        else:
            print(f"   {m:25s}: not in AMR matrix")
