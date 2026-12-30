#!/usr/bin/env python3
"""Select a stable canonical 20+20 differential reaction panel.

Selection rule: among FDR-significant (q<0.05), filtered true metabolic
reactions from the corrected MRSA-vs-MSSA analysis, take the 20 reactions
with the largest positive prevalence difference (MRSA-enriched) and the 20
with the largest negative prevalence difference (MSSA-enriched). Ties are
broken by q-value then reaction ID. This replaces the old odds-ratio extreme
selection, where many OR=0 ties made the MSSA side arbitrary.
"""
import re

import pandas as pd

DIV = "results/mrsa_vs_mssa_metabolic_filtered_CORRECTED.tsv"
RXN = "results/reaction_presence_absence.tsv"

d = pd.read_csv(DIV, sep="\t")
d["diff_pct"] = (d["MRSA_prevalence"] - d["MSSA_prevalence"]) * 100
sig = d[d.p_adjusted < 0.05].copy()

mrsa = (sig[sig.odds_ratio > 1]
        .sort_values(["diff_pct", "p_adjusted", "reaction"], ascending=[False, True, True])
        .head(20))
mssa = (sig[sig.odds_ratio < 1]
        .sort_values(["diff_pct", "p_adjusted", "reaction"], ascending=[True, True, True])
        .head(20))

sel = pd.concat([mrsa.assign(direction="MRSA-enriched"),
                 mssa.assign(direction="MSSA-enriched")], ignore_index=True)
sel.insert(0, "panel_rank", range(1, len(sel) + 1))
sel.to_csv("results/top40_selected_reactions_CORRECTED.tsv", sep="\t", index=False)

rxn = pd.read_csv(RXN, sep="\t", index_col=0)
# index is genome_id; normalise to bare accessions like the tree and AMR tables.
rxn.index = [re.search(r"(GC[AF]_\d+\.\d+)", str(x)).group(1) for x in rxn.index]
rxn = rxn[~rxn.index.duplicated(keep="first")]
rxn_subset = rxn[sel.reaction.tolist()].copy()
rxn_subset.index.name = "genome"
rxn_subset.to_csv("results/top40_reactions_subset_CORRECTED.tsv", sep="\t")

print("selected:", len(sel))
print(sel[["panel_rank", "reaction", "direction", "diff_pct", "odds_ratio", "p_adjusted"]]
      .to_string(index=False))
