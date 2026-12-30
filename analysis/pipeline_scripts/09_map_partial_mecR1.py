from pathlib import Path
import pandas as pd

ROOT = Path.home() / "Documents" / "s_aureus_large_scale"
accession = "GCF_026625485.1"
genome = "GCF_026625485.1_ASM2662548v1_genomic"

directory = ROOT / "genomes/all_3807/annotations" / accession
gff = directory / f"{genome}.gff3"
fna = directory / f"{genome}.fna"

print("=" * 75)
print("MEC R1 LOCUS MAPPING")
print("=" * 75)

# Inspect assembly FASTA headers
print("\nFASTA CONTIG HEADERS:")
with open(fna) as handle:
    for line in handle:
        if line.startswith(">"):
            print(line.strip())

# Read GFF3 features
features = []
with open(gff) as handle:
    for line in handle:
        if line.startswith("#"):
            continue
        fields = line.rstrip().split("\t")
        if len(fields) != 9 or fields[2] != "CDS":
            continue

        attributes = fields[8]
        features.append({
            "contig": fields[0],
            "start": int(fields[3]),
            "end": int(fields[4]),
            "strand": fields[6],
            "attributes": attributes
        })

df = pd.DataFrame(features)

# Locate all features annotated with mec-related terms
mask = df["attributes"].str.contains(
    r"mec|penicillin.binding|beta.lactam",
    case=False,
    regex=True
)

print("\nMEC/BETA-LACTAM-RELATED BAKTA FEATURES:")
print(df[mask].to_string(index=False))

# Show genes around the Bakta adapter protein mecA
adapter = df[
    df["attributes"].str.contains(
        "Adapter protein MecA", case=False, regex=False
    )
]

if not adapter.empty:
    row = adapter.iloc[0]
    print("\nNEIGHBORHOOD AROUND ADAPTER PROTEIN MecA:")
    nearby = df[
        (df["contig"] == row["contig"]) &
        (df["start"] <= row["end"] + 15000) &
        (df["end"] >= row["start"] - 15000)
    ].sort_values("start")

    print(nearby.to_string(index=False))

print("\nAMRFINDER mecR1 coordinates:")
print("Contig: NZ_CP113047.1")
print("Start: 1087572")
print("End:   1088489")
print("Coverage: 52.14%")

print("\nMapping and neighborhood inspection complete.")
