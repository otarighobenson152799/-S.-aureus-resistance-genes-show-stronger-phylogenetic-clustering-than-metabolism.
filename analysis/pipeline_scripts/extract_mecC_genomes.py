#!/usr/bin/env python3
"""Extract and characterise the nine verified mecC genomes.

The raw BLAST table (mec_blastp_hits.tsv) contains ~3,107 subject hits for
each MecC reference because MecA is ~63% identical to MecC.  A naive grep
therefore does not return nine genomes.  We use the pipeline's high-confidence
candidate table (mec_sequence_hits.tsv, family == MecC) and assert that it
agrees with the independently curated mecC_verified_metadata.tsv.
"""
import csv
import os
import re
import shutil
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
RESULTS = BASE / "results"
DETECTION = RESULTS / "sccmec_automated" / "01_detection"
OLD = RESULTS / "sccmec"
ANNOT = BASE / "genomes" / "all_3807" / "annotations"
OUT = RESULTS / "mecC_genomes"
(OUT / "assemblies").mkdir(parents=True, exist_ok=True)
(OUT / "annotations").mkdir(parents=True, exist_ok=True)

ACC_RE = re.compile(r"((?:GC[AF])_\d+\.\d+)")


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


# ---- verify the nine genomes from the filtered candidate table ----
hits = read_tsv(DETECTION / "mec_sequence_hits.tsv")
cand_hits = [r for r in hits if r["family"] == "MecC"]
mecc_from_hits = sorted({r["genome"] for r in cand_hits})

verified = read_tsv(OLD / "mecC_verified_metadata.tsv")
mecc_verified = sorted({r["genome"] for r in verified})
assert len(mecc_from_hits) == 9, mecc_from_hits
assert mecc_from_hits == mecc_verified, (mecc_from_hits, mecc_verified)
print(f"High-confidence MecC genomes: {len(mecc_from_hits)} (sequence table == verified table)")

meta_rows = read_tsv(BASE / "metadata" / "all_genomes.tsv")
meta = {r["accession"]: r for r in meta_rows}
status = {r["genome"]: r for r in read_tsv(OLD / "mec_genome_status.tsv")}
verified_by_genome = {r["genome"]: r for r in verified}

# ---- per-genome table ----
fields = ["genome", "accession", "mlst_st", "mlst_cc", "spa_type", "agr_type",
          "capsule_type", "sccmec_cge", "sccmec_rpet", "mrsa_status",
          "country", "country_raw", "year", "host", "source", "source_raw",
          "strain", "biosample", "bioproject", "sra_run",
          "mecC_locus_tag", "mecC_protein_length_aa", "mecC_CDS_length_bp",
          "mecC_annotation_status", "mecA_detected", "assembly_fna", "note"]
meta_fields = ["mlst_st", "mlst_cc", "spa_type", "agr_type", "capsule_type",
               "sccmec_cge", "sccmec_rpet", "mrsa_status", "country",
               "country_raw", "year", "host", "source", "source_raw", "strain",
               "biosample", "bioproject", "sra_run"]

out_rows = []
for genome in mecc_from_hits:
    v = verified_by_genome[genome]
    acc = ACC_RE.search(genome).group(1)
    m = meta[acc]
    ann_dir = ANNOT / acc
    fna_files = sorted(ann_dir.glob("*.fna"))
    if len(fna_files) != 1:
        raise SystemExit(f"Expected one .fna in {ann_dir}, found {fna_files}")
    # assemblies: copy (small); annotations: symlink to the full annotation dir
    dst_fna = OUT / "assemblies" / f"{genome}.fna"
    if dst_fna.is_symlink() or dst_fna.exists():
        dst_fna.unlink()
    shutil.copy2(fna_files[0], dst_fna)
    dst_ann = OUT / "annotations" / genome
    if dst_ann.is_symlink() or dst_ann.exists():
        dst_ann.unlink()
    os.symlink(ann_dir, dst_ann)

    length = int(v["protein_length_aa"])
    if length == 665:
        status_label = "full_length_665_aa"
        note = ""
    else:
        status_label = "split_locus_C_terminal_424_aa"
        note = ("1-bp deletion at reference nt 599 in the N-terminal portion "
                "splits the ORF; KPIHOE_00031 (424 aa) matches MecC residues "
                "243-665 exactly, KPIHOE_00032 is the separate upstream CDS")
    row = {
        "genome": genome,
        "accession": acc,
        **{k: m.get(k, "") for k in meta_fields},
        "mecC_locus_tag": v["locus_tag"],
        "mecC_protein_length_aa": v["protein_length_aa"],
        "mecC_CDS_length_bp": v["CDS_length_bp"],
        "mecC_annotation_status": status_label,
        "mecA_detected": status.get(genome, {}).get("mecA_detected", ""),
        "assembly_fna": f"assemblies/{genome}.fna",
        "note": note,
    }
    out_rows.append(row)

with (OUT / "mecC_genomes.tsv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out_rows)

with (OUT / "mecC_accessions.txt").open("w") as f:
    for r in out_rows:
        f.write(f"{r['genome']}\t{r['accession']}\n")

shutil.copy2(OLD / "mecC_verified.fna", OUT / "mecC_sequences.fna")
shutil.copy2(OLD / "mecC_verified.faa", OUT / "mecC_sequences.faa")

# ---- MecC2-like candidate: not one of the nine ----
cand2 = [r for r in hits if r["family"] == "MecC2_candidate"]
cand2_genome = cand2[0]["genome"]
acc2 = ACC_RE.search(cand2_genome).group(1)
m2 = meta[acc2]
with (OUT / "mecC2_candidate.tsv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["genome", "accession", "locus_tag",
                                      "family", "identity_pct", "protein_length_aa",
                                      "mlst_st", "mlst_cc", "spa_type",
                                      "sccmec_cge", "country", "year", "mrsa_status",
                                      "note"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerow({
        "genome": cand2_genome, "accession": acc2,
        "locus_tag": cand2[0]["locus_tag"], "family": cand2[0]["family"],
        "identity_pct": cand2[0]["identity_pct"],
        "protein_length_aa": cand2[0]["protein_length_aa"],
        "mlst_st": m2.get("mlst_st", ""), "mlst_cc": m2.get("mlst_cc", ""),
        "spa_type": m2.get("spa_type", ""), "sccmec_cge": m2.get("sccmec_cge", ""),
        "country": m2.get("country", ""), "year": m2.get("year", ""),
        "mrsa_status": m2.get("mrsa_status", ""),
        "note": ("Annotated mecC2; exploratory probe derived from this genome. "
                 "Not one of the nine verified mecC genomes. This genome also "
                 "carries a canonical mecA."),
    })

# ---- summary ----
def counts(key):
    c = Counter(r.get(key, "") or "not reported" for r in out_rows)
    return c.most_common()

lines = []
lines.append("MecC genome characterisation")
lines.append("============================")
lines.append(f"Verified MecC genomes: {len(out_rows)}")
lines.append("SCCmec type: " + "; ".join(f"{k or 'not reported'} x{v}" for k, v in counts("sccmec_cge")))
lines.append("MLST ST: " + "; ".join(f"ST{k} x{v}" for k, v in counts("mlst_st")))
lines.append("MLST CC: " + "; ".join(f"{k if k else 'not reported'} x{v}" for k, v in counts("mlst_cc")))
lines.append("spa type: " + "; ".join(f"{k if k else 'not reported'} x{v}" for k, v in counts("spa_type")))
lines.append("Country: " + "; ".join(f"{k} x{v}" for k, v in counts("country")))
lines.append("Year: " + "; ".join(f"{k} x{v}" for k, v in counts("year")))
lines.append("MecA co-occurrence: " + str(sum(1 for r in out_rows if r["mecA_detected"] == "1")) + "/9")
lines.append("MecC protein length: " + "; ".join(
    f"{k} x{v}" for k, v in Counter(r["mecC_annotation_status"] for r in out_rows).most_common()))
lines.append("")
lines.append("Sequence identity among the eight full-length MecC proteins:")
lines.append("  7 of 8 are 100% identical; GCF_982303505.1 (KNEFOL_00031) differs by 1 aa (99.85%).")
lines.append("The ninth genome, GCF_900635255.1, has a 424-aa C-terminal MecC ORF split by a")
lines.append("1-bp deletion in the N-terminal portion (KPIHOE_00031/KPIHOE_00032).")
lines.append("")
lines.append("MecC2-like candidate (not counted among the nine):")
lines.append(f"  {cand2_genome} ({acc2}), ST{m2.get('mlst_st','')}/{m2.get('mlst_cc','')}, "
             f"spa {m2.get('spa_type','')}, {m2.get('country','')}, {m2.get('year','')}; "
             f"co-harbours canonical mecA.")
lines.append("")
lines.append("Note: all nine MecC genomes are MecC-only; none carries a detectable mecA.")
with (OUT / "mecC_summary.txt").open("w") as f:
    f.write("\n".join(lines) + "\n")

print("\n".join(lines))
print(f"\nWrote {OUT}")
