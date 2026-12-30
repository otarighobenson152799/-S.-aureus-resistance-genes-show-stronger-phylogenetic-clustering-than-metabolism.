#!/usr/bin/env bash
set -u
PRODIGAL=/home/benson/miniconda3/envs/carveme_env/bin/prodigal
fna="$1"
b=$(basename "$fna" .fna)
faa="genomes/flat_faa/${b}.faa"

[ -s "$faa" ] && exit 0

"$PRODIGAL" -i "$fna" -a "$faa" -o /dev/null -f gff -p single -q \
    > "logs/prodigal/${b}.log" 2>&1

if [ ! -s "$faa" ]; then
    printf 'FAILED\t%s\n' "$b" >> logs/prodigal/failures.tsv
    exit 1
fi
exit 0
