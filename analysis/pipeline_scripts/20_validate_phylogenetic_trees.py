from pathlib import Path
from Bio import Phylo
from Bio import SeqIO
import pandas as pd

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"

TREE_DIR = ROOT / "results"
PASSING = ROOT / "results/checkm2/passing_genomes.txt"

TREES = [
    TREE_DIR / "phylogeny/saureus_core_140genes_48core_optimized.treefile",
    TREE_DIR / "phylogeny/saureus_core_140genes.treefile",
    TREE_DIR / "veryfasttree_core414.nwk",
    TREE_DIR / "veryfasttree_core414_boot.nwk",
    TREE_DIR / "meca_tree.treefile",
    TREE_DIR / "meca_tree.contree",
]

ALLELE_TREES = {"meca_tree.treefile", "meca_tree.contree"}
ALLELE_FASTA = TREE_DIR / "meca_cds_dedup.fna"
ALLELE_TIPS = {
    rec.id for rec in SeqIO.parse(str(ALLELE_FASTA), "fasta")
} if ALLELE_FASTA.exists() else set()

# Load final genome collection
expected = set(
    pd.read_csv(PASSING, header=None)[0]
    .astype(str).str.strip()
)

def normalize(x):
    x = str(x).strip()
    return "_".join(x.split("_")[:2])

expected_normalized = {normalize(x) for x in expected}

print("=" * 75)
print("PHYLOGENETIC TREE VALIDATION")
print("Expected genomes:", len(expected))
print("=" * 75)

summary = []

for treefile in TREES:

    print("\n" + "-" * 75)
    print("TREE:", treefile.name)

    if not treefile.exists():
        print("FILE NOT FOUND")
        continue

    try:
        tree = Phylo.read(str(treefile), "newick")

        tips = [
            tip.name for tip in tree.get_terminals()
            if tip.name is not None
        ]

        if treefile.name in ALLELE_TREES:
            # The mecA trees are 99 unique allele trees, not 3,699-genome trees.
            normalized_tips = set(tips)
            expected_set = ALLELE_TIPS
            scope = "mecA unique alleles"
        else:
            normalized_tips = {normalize(x) for x in tips}
            expected_set = expected_normalized
            scope = "genomes"

        matched = normalized_tips & expected_set
        missing = expected_set - normalized_tips
        extra = normalized_tips - expected_set

        print("Total tips:", len(tips))
        print("Unique tip labels:", len(set(tips)))
        print("Matched expected genomes:", len(matched))
        print("Missing expected genomes:", len(missing))
        print("Extra tip labels:", len(extra))

        print("Rooted:", tree.rooted)

        if tree.root.branch_length is not None:
            print("Root branch length:", tree.root.branch_length)

        print("\nFirst 10 tip labels:")
        for tip in tips[:10]:
            print(" ", tip)

        if missing:
            print("\nFirst 10 missing genome IDs:")
            for x in sorted(missing)[:10]:
                print(" ", x)

        if extra:
            print("\nFirst 10 extra labels:")
            for x in sorted(extra)[:10]:
                print(" ", x)

        summary.append({
            "tree": treefile.name,
            "scope": scope,
            "tips": len(tips),
            "unique_tips": len(set(tips)),
            "matched": len(matched),
            "missing": len(missing),
            "extra": len(extra),
            "expected": len(expected_set),
            "match_percent": round(
                100 * len(matched) / len(expected_set), 2
            ) if expected_set else None,
            "note": (
                "99 unique mecA alleles; not a 3,699-genome tree"
                if treefile.name in ALLELE_TREES else
                "IQ-TREE deduplicated identical sequences and the run did not finish; 3,301 tips"
                if "140genes" in treefile.name else
                "complete 3,699-tip tree used for final analyses"
                if "core414" in treefile.name else ""
            )
        })

    except Exception as e:
        print("ERROR:", str(e))

if summary:
    result = pd.DataFrame(summary)
    output = ROOT / "figures/source_data/figure5_tree_validation.csv"
    output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output, index=False)

    print("\n" + "=" * 75)
    print("SUMMARY")
    print("=" * 75)
    print(result.to_string(index=False))
    print("\nSaved:", output)
