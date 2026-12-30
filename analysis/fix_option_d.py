#!/usr/bin/env python3
"""Validate genome-ID handling in the strict Panaroo gene_data.csv.

This replaces the old fix_option_d.py, which applied Path(gff_file).stem to
every row.  In the strict run `gff_file` already contains bare genome IDs such
as GCA_008934035.1_ASM893403v1_genomic.  pathlib treats the version dot as a
file extension, so Path(...).stem returns GCA_008934035 and the join breaks
(observed: 0/517,860 core loci recovered).

The correct rule is:
  * if gff_file is a genuine path, take the basename and strip .gff/.gff3;
  * if it is already a bare genome ID, use it verbatim.

This script validates that rule and writes a report.  It intentionally does
not create a 12 GB duplicate table; the corrected extraction
(extract_core_genes.py) streams gene_data.csv and joins through
gene_presence_absence.csv.
"""
import csv
import os
import time
from pathlib import Path

BASE = Path(__file__).resolve().parent
PAN = BASE / "results" / "panaroo_strict_4threads"
REPORT = PAN / "genome_id_validation.txt"


def main():
    with (PAN / "gene_presence_absence.csv").open(newline="") as f:
        header = next(csv.reader(f))
    matrix_genomes = set(header[3:])

    nrows = 0
    n_pathlike = 0
    n_blind_stem_changed = 0
    n_correct_stem_changed = 0
    bad_examples = []
    unknown = set()
    start = time.time()

    with (PAN / "gene_data.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            nrows += 1
            gff = row["gff_file"]
            is_path = (os.sep in gff) or ("/" in gff)
            if is_path:
                n_pathlike += 1
            if Path(gff).stem != gff:
                n_blind_stem_changed += 1
                if len(bad_examples) < 5:
                    bad_examples.append(f"{gff} -> {Path(gff).stem}")
            if is_path:
                stemmed = Path(gff).stem
                if stemmed != gff:
                    n_correct_stem_changed += 1
                gid = stemmed
            else:
                gid = gff
            if gid not in matrix_genomes:
                unknown.add(gff)
            if nrows % 1000000 == 0:
                print(f"  {nrows} rows, {time.time()-start:.0f}s", flush=True)

    with REPORT.open("w") as out:
        out.write("Genome-ID validation for strict Panaroo gene_data.csv\n")
        out.write("=====================================================\n")
        out.write(f"rows: {nrows}\n")
        out.write(f"matrix genomes: {len(matrix_genomes)}\n")
        out.write(f"gff_file values containing a path separator: {n_pathlike}\n")
        out.write(f"rows where blind Path(gff_file).stem would change the ID: {n_blind_stem_changed}\n")
        out.write(f"rows where a correct path-only stem changes the ID: {n_correct_stem_changed}\n")
        out.write(f"IDs not found in the matrix after the correct rule: {len(unknown)}\n")
        out.write("\nExamples of the blind-stem trap:\n")
        for example in bad_examples:
            out.write(f"  {example}\n")
        out.write("\nConclusion: use bare genome IDs verbatim; only strip .gff/.gff3\n")
        out.write("from genuine file paths. The old gene_data_fixed.csv (if present)\n")
        out.write("is invalid because its genome_id column was blindly stemmed.\n")

    print(f"rows={nrows} pathlike={n_pathlike} blind_stem_changed={n_blind_stem_changed} "
          f"correct_stem_changed={n_correct_stem_changed} unknown={len(unknown)}")
    print(f"report: {REPORT}")


if __name__ == "__main__":
    main()
