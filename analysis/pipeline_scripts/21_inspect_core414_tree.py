from pathlib import Path
from Bio import Phylo
import pandas as pd
import numpy as np

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"

TREE = ROOT / "results/veryfasttree_core414_boot.nwk"
TREE2 = ROOT / "results/veryfasttree_core414.nwk"

tree = Phylo.read(str(TREE), "newick")
tree2 = Phylo.read(str(TREE2), "newick")

tips = tree.get_terminals()
internal = tree.get_nonterminals()

print("=" * 70)
print("CORE414 BOOTSTRAP TREE INSPECTION")
print("=" * 70)

print("Terminal tips:", len(tips))
print("Internal nodes:", len(internal))
print("Tree rooted:", tree.rooted)
print("Total branch length:", tree.total_branch_length())

# Inspect internal-node confidence values
supports = []

for clade in internal:
    if clade.confidence is not None:
        supports.append(float(clade.confidence))
    elif clade.name is not None:
        try:
            supports.append(float(clade.name))
        except ValueError:
            pass

print("\nBOOTSTRAP SUPPORT")
print("Nodes with support values:", len(supports))

if supports:
    s = np.array(supports)
    print("Minimum:", np.min(s))
    print("Median:", np.median(s))
    print("Mean:", np.mean(s))
    print("Maximum:", np.max(s))

    # The VeryFastTree support values in this file are on a 0-1 scale.
    for threshold in [0.5, 0.7, 0.8, 0.9, 0.95, 0.98]:
        print(
            f"Support >= {threshold}: "
            f"{np.sum(s >= threshold)} ({100*np.mean(s >= threshold):.1f}%)"
        )
else:
    print("No numeric support values detected.")

print("\nBRANCH LENGTHS")
lengths = [
    c.branch_length for c in tree.find_clades()
    if c.branch_length is not None
]
print("Branches with lengths:", len(lengths))
print("Minimum:", min(lengths) if lengths else None)
print("Median:", np.median(lengths) if lengths else None)
print("Maximum:", max(lengths) if lengths else None)

print("\nCOMPARISON WITH NON-BOOTSTRAP TREE")
print("Bootstrap tree tips:", len(tree.get_terminals()))
print("Non-bootstrap tree tips:", len(tree2.get_terminals()))

print("\nFIRST 15 TIP LABELS")
for tip in tips[:15]:
    print(tip.name)

# Inspect alignment files
alignment_candidates = [
    ROOT / "results/core_gene_supermatrix.fa",
    ROOT / "results/veryfasttree_core414.aln",
    ROOT / "results/veryfasttree_core414.fasta",
    ROOT / "results/veryfasttree_core414_alignment.fasta",
    ROOT / "results/veryfasttree_core414.phy",
]

print("\nPOSSIBLE CORE414 ALIGNMENT FILES")
for p in alignment_candidates:
    if p.exists():
        print(p, p.stat().st_size, "bytes")

print("\nInspection complete.")
