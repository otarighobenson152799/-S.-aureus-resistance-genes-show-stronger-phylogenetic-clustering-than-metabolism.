#!/bin/bash
# Batch Bakta annotation — all 3,801 genomes
# 4 parallel jobs × 8 threads each = 32 threads (of 96 available)

GENOME_DIR=~/Documents/s_aureus_large_scale/genomes/all_3807/ncbi_dataset/data
OUT_DIR=~/Documents/s_aureus_large_scale/genomes/all_3807/annotations
DB=~/Documents/s_aureus_large_scale/bakta_db/db-light
THREADS=8
PARALLEL=4

mkdir -p "$OUT_DIR"

annotate_one() {
    genome_dir="$1"
    acc=$(basename "$genome_dir")
    out="$OUT_DIR/$acc"
    if [ -d "$out" ] && ls "$out"/*.gff3 >/dev/null 2>&1; then
        echo "SKIP: $acc"
        return 0
    fi
    fasta=$(ls "$genome_dir"/*.fna 2>/dev/null | head -1)
    [ -z "$fasta" ] && echo "NOFASTA: $acc" && return 1
    echo "START: $acc  $(date +%H:%M:%S)"
    bakta --db "$DB" --output "$out" --threads "$THREADS" \
          --genus Staphylococcus --species aureus "$fasta" \
          > /dev/null 2>&1
    if [ $? -eq 0 ]; then
        echo "DONE:  $acc  $(date +%H:%M:%S)"
    else
        echo "FAIL:  $acc  $(date +%H:%M:%S)"
    fi
}
export -f annotate_one
export OUT_DIR DB THREADS

ls -d "$GENOME_DIR"/GC*/ | \
    xargs -n 1 -P "$PARALLEL" -I {} bash -c 'annotate_one "$@"' _ {}

echo ""
echo "==========================================="
echo "Finished at: $(date)"
echo "Annotated: $(ls -d "$OUT_DIR"/*/ 2>/dev/null | wc -l) / 3801"
echo "Failed:    $(grep -c FAIL /dev/null 2>/dev/null || true)"
