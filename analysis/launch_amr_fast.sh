#!/bin/bash
set -u
mkdir -p results/h4_amr_fast logs
N=${1:-44}

for f in run_phylod_one_amr.R results/amr_tree_prepped.rds results/amr_mat_prepped.rds results/amr54_list.txt; do
  [ -s "$f" ] || { echo "FATAL missing: $f"; exit 1; }
done
echo "workers = $N | genes = $(wc -l < results/amr54_list.txt)"

i=0
while IFS= read -r g; do
  [ -z "$g" ] && continue
  i=$((i+1))
  safe=$(printf '%02d_%s' "$i" "$(printf '%s' "$g" | tr -c 'A-Za-z0-9_.-' '_')")
  out="results/h4_amr_fast/${safe}.tsv"
  if [ -s "$out" ]; then echo "skip (done): $g"; continue; fi
  while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 0.5; done
  Rscript run_phylod_one_amr.R "$g" "$out" 1000 \
    > "results/h4_amr_fast/${safe}.log" 2>&1 &
done < results/amr54_list.txt
wait
echo "ALL WORKERS FINISHED"
