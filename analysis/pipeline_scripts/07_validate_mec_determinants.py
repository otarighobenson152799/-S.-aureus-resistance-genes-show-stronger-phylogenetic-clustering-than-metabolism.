import pandas as pd
from pathlib import Path

ROOT = Path(".")

amr = pd.read_csv(
    ROOT / "figures/source_data/figure2_v2_amr_records.csv",
    low_memory=False
)

metadata = pd.read_csv(
    ROOT / "metadata/all_genomes.tsv",
    sep="\t",
    low_memory=False
)

passing = {
    x.strip()
    for x in (ROOT / "results/checkm2/passing_genomes.txt")
    .read_text().splitlines()
    if x.strip()
}

short_to_full = {
    "_".join(x.split("_")[:2]): x
    for x in passing
}

metadata = metadata[
    metadata["accession"].astype(str).isin(short_to_full)
].copy()

metadata["genome"] = metadata["accession"].map(short_to_full)

# Exact determinant sets
determinants = {}

for gene in ["mecA", "mecC", "mecC2"]:
    determinants[gene] = set(
        amr.loc[
            amr["Element symbol"].astype(str) == gene,
            "genome"
        ]
    )

print("=" * 70)
print("METHICILLIN DETERMINANT VALIDATION")
print("=" * 70)

for gene, genomes in determinants.items():
    print(f"{gene}: {len(genomes)} genomes")

# Genome-level determinant profile
for gene, genomes in determinants.items():
    metadata[gene + "_detected"] = metadata["genome"].isin(genomes)

metadata["any_mec_detected"] = metadata[
    ["mecA_detected", "mecC_detected", "mecC2_detected"]
].any(axis=1)

print("\nDETERMINANT OVERLAP")
print(pd.crosstab(
    metadata["mecA_detected"],
    metadata["mecC_detected"]
))

print("\nCOMBINED DETECTED DETERMINANTS")
print(
    metadata[
        ["mecA_detected", "mecC_detected", "mecC2_detected"]
    ].value_counts().to_string()
)

print("\nEXACT SCCmec CGE DISTRIBUTION")
print(metadata["sccmec_cge"].value_counts().to_string())

print("\nSCCmec XI ONLY")
xi = metadata[
    metadata["sccmec_cge"].astype(str).str.fullmatch(
        r"SCCmec_type_XI\(8E\)",
        na=False
    )
]

print(xi[
    ["accession", "sccmec_cge", "sccmec_rpet",
     "mecA_detected", "mecC_detected", "mecC2_detected"]
].to_string(index=False))

print("\nSCCmec CATEGORY VS ANY MEC DETECTION")
print(pd.crosstab(
    metadata["sccmec_cge"],
    metadata["any_mec_detected"]
).to_string())

# Save integrated genome-level table
out = ROOT / "figures/source_data"
out.mkdir(parents=True, exist_ok=True)

metadata.to_csv(
    out / "figure2_methicillin_determinant_metadata.csv",
    index=False
)

print("\nSaved genome-level validation table.")
print("Validation completed.")
