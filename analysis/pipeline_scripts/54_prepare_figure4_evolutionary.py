#!/usr/bin/env python3
"""Prepare Figure 4 evolutionary-signal source tables."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path("/home/benson/Documents/s_aureus_large_scale")
RES = ROOT / "results"; SRC = ROOT / "figures" / "source_data"

# H4 AMR
h4 = pd.read_csv(RES / "h4_fritz_purvis_D_amr_classified.tsv", sep="\t")
h4["prevalence_pct"] = h4.n_pos / 3699 * 100
h4.to_csv(SRC / "figure4_panelA_h4_amr.csv", index=False)

# H4 metabolic top40
sel = pd.read_csv(RES / "top40_selected_reactions_CORRECTED.tsv", sep="\t")
names = pd.read_csv(RES / "top40_selected_reactions_CORRECTED_named.tsv", sep="\t")
d = pd.read_csv(RES / "metabolic_reactions_phylo_signal_CORRECTED.tsv", sep="\t")
r = sel.merge(names[["reaction", "reaction_name"]], on="reaction", how="left").merge(
    d[["reaction", "D", "p_random", "p_brownian", "n_pos", "n_neg"]], on="reaction", how="left")
r["reaction_name"] = r["reaction_name"].fillna(r["reaction"])
r["brownian_compatible"] = np.where(r.p_brownian > 0.5, "Brownian-compatible", "Departs")
r.to_csv(SRC / "figure4_panelB_h4_metabolic.csv", index=False)

# H2 site-level FEL/MEME
fel = json.load(open(RES / "hyphy_fel.json"))
meme = json.load(open(RES / "hyphy_meme.json"))
fel_rows = np.array(fel["MLE"]["content"]["0"], dtype=float)
meme_rows = np.array(meme["MLE"]["content"]["0"], dtype=float)
codons = np.arange(1, fel_rows.shape[0] + 1)
site = pd.DataFrame({
    "codon": codons,
    "FEL_p": fel_rows[:, 4],
    "MEME_p": meme_rows[:, 6],
    "FEL_neg_log10_p": -np.log10(np.clip(fel_rows[:, 4], 1e-300, 1)),
    "MEME_neg_log10_p": -np.log10(np.clip(meme_rows[:, 6], 1e-300, 1)),
})
site.to_csv(SRC / "figure4_panelC_h2_sites.csv", index=False)
h2 = pd.DataFrame([
    ("BUSTED episodic positive selection", "p=0.0005393", "LRT=13.6643"),
    ("GARD recombination", "no breakpoints", "baseline AICc 7539.58"),
    ("FEL negative p<=0.1", "3 sites", "codons 25, 156, 186"),
    ("FEL negative p<=0.05", "0 sites", "0 positive sites"),
    ("MEME episodic p<=0.1", "1 site", "codon 279; p=0.0345"),
    ("FEL/MEME/BUSTED alignment", "279 codons", "99 sequences, 49 distinct, 10 parsimony-informative sites"),
    ("GARD alignment", "2,009 nt", "82 variable sites"),
], columns=["analysis", "result", "detail"])
h2.to_csv(SRC / "figure4_panelC_h2_summary.csv", index=False)

# H1
h1 = pd.read_csv(SRC / "figure1_panelG_h1_linkage.csv")
h1.to_csv(SRC / "figure4_panelD_h1_linkage.csv", index=False)

# H5
h5 = pd.read_csv(RES / "degraded_mrsa_H5_final.tsv", sep="\t")
st = h5.ST.astype(str).value_counts().rename_axis("ST").reset_index(name="genomes")
st.to_csv(SRC / "figure4_panelE_h5_st.csv", index=False)
print("h4 amr", h4.shape)
print("h4 metabolic", r.shape, r.brownian_compatible.value_counts().to_dict(), r.D.min(), r.D.max())
print("h2 sites", site.shape, "FEL p<=.1", int((site.FEL_p <= .1).sum()), "MEME p<=.1", int((site.MEME_p <= .1).sum()))
print("h1", h1.shape)
print("h5", h5.shape, "H5 H1 overlap", (h1.shape[0]))
print(st.head(10).to_string(index=False))
