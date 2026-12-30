#!/bin/bash
for f in \
  results/metabolic_CC_adjusted_association.tsv \
  results/metabolic_CC_adjustment_flow.tsv \
  results/metabolic_CC_adjustment_summary.tsv \
  results/reaction_presence_absence.tsv \
  results/metabolic_ST_adjusted_association.tsv \
  results/top40_reactions_subset_CORRECTED.tsv ; do

  echo "============================================================"
  echo "FILE: $f"
  echo "============================================================"
  if [ ! -f "$f" ]; then
    echo "  (missing)"
    continue
  fi
  echo "  rows: $(wc -l < "$f")"
  echo "  cols: $(head -1 "$f" | awk -F'\t' '{print NF}')"
  echo "  --- header (first 12 cols) ---"
  head -1 "$f" | tr '\t' '\n' | head -12 | nl
  echo "  --- first 2 rows (first 8 cols) ---"
  head -3 "$f" | tail -2 | cut -f1-8
  echo
done
