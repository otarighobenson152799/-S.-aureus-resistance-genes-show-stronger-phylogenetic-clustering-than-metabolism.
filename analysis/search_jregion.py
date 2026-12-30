import csv, glob, os, re
from collections import defaultdict, Counter

# ------------------------------------------------------------
# 1. Find J-region / SCCmec output files
# ------------------------------------------------------------
print("="*70)
print("1. SEARCHING FOR J-REGION / SCCmec OUTPUT FILES")
print("="*70)

patterns = ['*jregion*', '*J_region*', '*sccmec*', '*SCCmec*', '*ccr*', '*mec_complex*']
found = set()
for p in patterns:
    for f in glob.glob(f'results/**/{p}', recursive=True):
        if os.path.isfile(f):
            found.add(f)
    for f in glob.glob(f'**/{p}', recursive=True):
        if os.path.isfile(f):
            found.add(f)

for f in sorted(found):
    print(f"  {os.path.getsize(f):>10} bytes  {f}")

# ------------------------------------------------------------
# 2. Look for a per-genome J-region table
# ------------------------------------------------------------
print()
print("="*70)
print("2. CANDIDATE PER-GENOME TABLES")
print("="*70)

candidates = [f for f in found if f.endswith(('.tsv', '.csv', '.txt'))]
for f in sorted(candidates):
    try:
        with open(f) as fh:
            head = fh.readline().strip()
        print(f"  {f}")
        print(f"    header: {head[:200]}")
    except Exception:
        pass

# ------------------------------------------------------------
# 3. Load AMR matrix for cross-check
# ------------------------------------------------------------
print()
print("="*70)
print("3. LOADING AMR MATRIX (3,699 genomes)")
print("="*70)

amr = {}
with open('results/amrfinder_presence_absence_qc3699_bare.tsv') as f:
    r = csv.reader(f, delimiter='\t')
    hdr = next(r)
    for row in r:
        amr[row[0]] = dict(zip(hdr[1:], row[1:]))

print(f"  genomes in AMR matrix: {len(amr)}")
print(f"  AMR symbols: {len(hdr)-1}")

# ------------------------------------------------------------
# 4. J-region co-selection marker genes to cross-check
#    (Tn554 -> ermA, aad9/spc; pUB110 -> ant(4')/aadD;
#     pT181 -> tet; Tn4001 -> aacA-aphD; arsenic -> ars)
# ------------------------------------------------------------
markers = {
    'Tn554':   ['ermA', 'erm(A)', 'aad9', 'spc', 'ant(9)-Ia'],
    'pUB110':  ['ant(4\')-Ib', 'ant(4\')-Ia', 'aadD', 'aadD1', 'ant(4\')'],
    'pT181':   ['tetK', 'tet(L)', 'tetA', 'tet'],
    'Tn4001':  ['aacA-aphD', 'aac(6\')-Ie/aph(2\'\')-Ia', 'aph(2\'\')-Ia'],
    'arsenic': ['arsC', 'arsB', 'arsR'],
}

print()
print("="*70)
print("4. J-REGION MARKER GENES IN AMR MATRIX")
print("="*70)
for element, genes in markers.items():
    hits = 0
    for g in genes:
        if g in hdr:
            hits += sum(1 for v in amr.values() if v.get(g) == '1')
    print(f"  {element:10s} -> {genes}  (total positive calls: {hits})")

# ------------------------------------------------------------
# 5. If a J-region summary table exists, print it
# ------------------------------------------------------------
print()
print("="*70)
print("5. J-REGION SUMMARY (if found)")
print("="*70)

# Try common names
for cand in ['results/jregion_summary.tsv', 'results/J_region_summary.tsv',
             'results/sccmec/jregion_summary.tsv', 'results/sccmec_automated/jregion_summary.tsv']:
    if os.path.exists(cand):
        print(f"  FOUND: {cand}")
        with open(cand) as f:
            for i, line in enumerate(f):
                if i < 20:
                    print("   ", line.rstrip())
                else:
                    break
