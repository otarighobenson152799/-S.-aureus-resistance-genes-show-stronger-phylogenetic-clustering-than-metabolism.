#!/usr/bin/env bash
set -u
CARVE=/home/benson/miniconda3/envs/carveme_env/bin/carve
faa="$1"
b=$(basename "$faa" .faa)
out="results/metabolic_models/${b}.xml"
log="logs/carveme/${b}.log"
[ -s "$out" ] && exit 0

"$CARVE" "$faa" -g LB -i LB --diamond-args "--more-sensitive --top 10 --threads 2" \
         -o "$out" > "$log" 2>&1

if [ ! -s "$out" ]; then
  printf 'NO_OUTPUT\t%s\n' "$b" >> logs/carveme/failures.tsv; exit 1
fi
if grep -qi "not in database" "$log"; then
  printf 'BAD_MEDIUM\t%s\n' "$b" >> logs/carveme/failures.tsv
  mv "$out" results/quarantine_bad_models/; exit 1
fi
n=$(grep -c "<reaction " "$out")
if [ "$n" -lt 800 ]; then
  printf 'LOW_REACTIONS\t%s\t%s\n' "$b" "$n" >> logs/carveme/failures.tsv
  mv "$out" results/quarantine_bad_models/; exit 1
fi
exit 0
