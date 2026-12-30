#!/usr/bin/env python3
"""Recompute metabolic divergence on the clean, non-pseudo reaction set.

Corrections relative to the original tables:
  * remove the biomass reaction (meta_Growth) and 9 meta_R_sink_* pseudo-reactions;
  * define MRSA as mecA+ or mecC+ (n=1,699) and MSSA as neither (n=2,000);
    the original analysis used mecA+ vs mecA- and put the 9 mecC genomes in MSSA;
  * compute BH over the 3,225 clean reaction features.

Outputs are separate _CORRECTED tables; the original files are retained.
"""
import re

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

AMR = "results/amrfinder_presence_absence_qc3699_bare.tsv"
RXN = "results/reaction_presence_absence.tsv"
OLD_FILTERED = "results/mrsa_vs_mssa_metabolic_filtered.tsv"


def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj = ranked * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.minimum(adj, 1.0)
    out = np.empty(n)
    out[order] = adj
    return out


def compare(rxn, g1, g2, name1, name2, out):
    n1, n2 = int(g1.sum()), int(g2.sum())
    rows = []
    for col in rxn.columns:
        a = int(rxn.loc[g1, col].sum())
        c = int(rxn.loc[g2, col].sum())
        odds, p = fisher_exact([[a, n1 - a], [c, n2 - c]])
        rows.append((col, a, n1 - a, a / n1, c, n2 - c, c / n2, odds, p))
    df = pd.DataFrame(rows, columns=[
        "reaction", f"{name1}_present", f"{name1}_absent", f"{name1}_prevalence",
        f"{name2}_present", f"{name2}_absent", f"{name2}_prevalence",
        "odds_ratio", "p_value",
    ])
    df["p_adjusted"] = bh(df["p_value"].values)
    df.to_csv(out, sep="\t", index=False)
    sig = df[df.p_adjusted < 0.05]
    print(out, df.shape, "sig", len(sig),
          "group1", int((sig.odds_ratio > 1).sum()),
          "group2", int((sig.odds_ratio < 1).sum()), f"n1={n1} n2={n2}")
    return df


amr = pd.read_csv(AMR, sep="\t", index_col=0)
rxn = pd.read_csv(RXN, sep="\t", index_col=0)
rxn.index = [re.search(r"(GC[AF]_\d+\.\d+)", str(x)).group(1) for x in rxn.index]
rxn = rxn[~rxn.index.duplicated(keep="first")].loc[amr.index]

pseudo = [c for c in rxn.columns if c == "meta_Growth" or c.startswith("meta_R_sink_")]
rxn_clean = rxn.drop(columns=pseudo)
print("dropped pseudo features:", len(pseudo))
print("clean reaction features:", rxn_clean.shape[1])

# Preserve the original filter definition but drop pseudo-reactions.
old = pd.read_csv(OLD_FILTERED, sep="\t", usecols=["reaction"])
true_set = (set(old.reaction) - set(pseudo)) & set(rxn_clean.columns)
print("filtered true metabolic reactions:", len(true_set))

groups = {
    "MRSA": (amr["mecA"].values == 1) | (amr["mecC"].values == 1),
    "MSSA": (amr["mecA"].values == 0) & (amr["mecC"].values == 0),
    "mecA": amr["mecA"].values == 1,
    "not_mecA": amr["mecA"].values == 0,
    "mecC": amr["mecC"].values == 1,
}
print({k: int(v.sum()) for k, v in groups.items()})

df = compare(
    rxn_clean, groups["MRSA"], groups["MSSA"], "MRSA", "MSSA",
    "results/mrsa_vs_mssa_metabolic_divergence_CORRECTED.tsv",
)
df["is_metabolic"] = df.reaction.isin(true_set)
df[df.is_metabolic].to_csv(
    "results/mrsa_vs_mssa_metabolic_filtered_CORRECTED.tsv", sep="\t", index=False
)
print("filtered clean table:", int(df.is_metabolic.sum()), "rows")

# Sensitivity: mecA-only contrast.
compare(
    rxn_clean, groups["mecA"], groups["not_mecA"], "mecApos", "mecAneg",
    "results/mecA_vs_mecAneg_metabolic_divergence_CORRECTED.tsv",
)

# MecC vs MecA on the same clean matrix.
df_mecc = compare(
    rxn_clean, groups["mecC"], groups["mecA"], "MecC", "MecA",
    "results/mecc_vs_meca_metabolic_divergence_CORRECTED.tsv",
)
df_mecc["is_metabolic"] = df_mecc.reaction.isin(true_set)
df_mecc[df_mecc.is_metabolic].to_csv(
    "results/mecc_vs_meca_metabolic_filtered_CORRECTED.tsv", sep="\t", index=False
)
print("MecC filtered clean table:", int(df_mecc.is_metabolic.sum()), "rows")
