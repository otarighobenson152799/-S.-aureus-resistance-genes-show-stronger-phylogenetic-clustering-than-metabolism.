#!/usr/bin/env python3
"""Prepare the source tables for Figure 2 (metabolic divergence)."""
from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
RES = ROOT / "results"
SRC = ROOT / "figures" / "source_data"
SRC.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Names and top-40 reactions
# ---------------------------------------------------------------------------
names = pd.read_csv(RES / "reaction_names_from_models.tsv", sep="\t")
div = pd.read_csv(RES / "mrsa_vs_mssa_metabolic_filtered_CORRECTED.tsv", sep="\t")
div = div.merge(names[["reaction", "reaction_name"]], on="reaction", how="left")
div["reaction_name"] = div["reaction_name"].fillna(div["reaction"].str.replace("meta_R_", "", regex=False))
div.to_csv(SRC / "figure2_panelA_divergence.csv", index=False)

top = pd.read_csv(RES / "top40_selected_reactions_CORRECTED_named.tsv", sep="\t")
top["reaction_name"] = top["reaction_name"].fillna(top["reaction"].str.replace("meta_R_", "", regex=False))

SHORT = {
    "NADH dehydrogenase (menaquinone-8 & 0 protons)": "NADH dehydrogenase (MK-8)",
    "NADH dehydrogenase (ubiquinone-8 )": "NADH dehydrogenase (UQ-8)",
    "NADH dehydrogenase (demethylmenaquinone-8 & 0 protons)": "NADH dehydrogenase (DMK-8)",
    "Propanoyl-CoA:NADP+ 2-oxidoreductase": "Propanoyl-CoA oxidoreductase",
    "Quinol monooxygenase (Ubiquinol-8)": "Quinol monooxygenase (UQ-8)",
    "4'-Phosphopantothenate:L-cysteine ligase": "4'-Phosphopantothenate ligase",
    "Citrate transport via succinate antiport (periplasm)": "Citrate transport (succinate antiport)",
    "Citrate transport out via proton antiport (periplasm)": "Citrate transport (H+ antiport)",
    "L-Lactaldehyde:NADP+ 1-oxidoreductase": "L-Lactaldehyde oxidoreductase",
    "Glycine betaine transport via proton antiport (periplasm)": "Glycine betaine transport",
    "Iron (II) transport in via proton symport (periplasm)": "Iron(II) transport",
    "Quinol monooxygenase (menaquinol 8)": "Quinol monooxygenase (MQ-8)",
    "Protoporphyrinogen oxidase (anaerobic, menaquinone)": "Protoporphyrinogen oxidase",
    "Purine-nucleoside phosphorylase (Adenosine)": "Purine-nucleoside phosphorylase",
    "Phosphate transport in via three Na+ symporter (periplasm)": "Phosphate transport (Na+)",
    "Manganese (Mn+2) transport in via proton symport (periplasm)": "Manganese transport",
    "Zinc  Zn2  transport out via proton antiport  periplasmexternal": "Zinc transport",
    "ATP synthase (four protons for one ATP) (periplasm)": "ATP synthase",
    "1,4-dihydroxy-2-naphthoate octaprenyltransferase": "DHNA octaprenyltransferase",
    "Hydrolysis of Leucylleucine in the small intestine for cellular uptake": "Leu-Leu hydrolysis",
    "Lacaldehyde reductase (S-propane-1,2-diol forming)": "Lacaldehyde reductase",
    "D-arabinose transport via proton antiport (periplasm)": "D-Arabinose transport",
    "Phosphatidate phosphatase (n-C16:0)": "Phosphatidate phosphatase (C16:0)",
    "Phosphatidate phosphatase (n-C16:1)": "Phosphatidate phosphatase (C16:1)",
    "Phosphatidate phosphatase (n-C18:0)": "Phosphatidate phosphatase (C18:0)",
    "Phosphatidate phosphatase (n-C18:1)": "Phosphatidate phosphatase (C18:1)",
}


def short_label(name):
    s = str(name).strip()
    s = SHORT.get(s, s)
    s = s.replace("NADH dehydrogenase (menaquinone-8 & 0 protons)", "NADH dehydrogenase (MK-8)")
    s = s.replace("DUTP diphosphatase", "dUTP diphosphatase")
    s = s.replace("Glutathione oxidoreductase", "Glutathione oxidoreductase")
    if len(s) > 38:
        s = s[:36] + "…"
    return s


top["short_name"] = top["reaction_name"].map(short_label)
top.to_csv(SRC / "figure2_panelB_top40.csv", index=False)

# ---------------------------------------------------------------------------
# Network size and FBA growth
# ---------------------------------------------------------------------------
qc = pd.read_csv(RES / "metabolic_model_qc.tsv", sep="\t")
qc["genome"] = qc["genome"].map(lambda x: re.search(r"(GC[AF]_\d+\.\d+)", str(x)).group(1))
g = pd.read_csv(RES / "h3_fba_growth_v3.tsv", sep="\t")
lac = pd.read_csv(RES / "h3_fba_lactate.tsv", sep="\t")
amr = pd.read_csv(RES / "amrfinder_presence_absence_qc3699_bare.tsv", sep="\t", index_col=0)
fdf = (qc[["genome", "n_reactions", "n_metabolites", "n_genes"]]
       .merge(g[["genome", "growth", "status"]], on="genome", how="left")
       .merge(lac[["genome", "growth"]].rename(columns={"growth": "growth_lactate"}), on="genome", how="left"))
fdf["group"] = np.where(((amr["mecA"] == 1) | (amr["mecC"] == 1)).reindex(fdf.genome).values,
                        "MRSA", "MSSA")
fdf.to_csv(SRC / "figure2_panelEF_network_growth.csv", index=False)

stats = []
for col, label in [("n_reactions", "Reactions per model"),
                   ("growth", "Predicted growth (glucose)"),
                   ("growth_lactate", "Predicted growth (lactate)")]:
    a = fdf.loc[fdf.group == "MRSA", col].dropna()
    b = fdf.loc[fdf.group == "MSSA", col].dropna()
    stats.append({
        "variable": col, "label": label,
        "MRSA_n": len(a), "MSSA_n": len(b),
        "MRSA_median": a.median(), "MSSA_median": b.median(),
        "MRSA_mean": a.mean(), "MSSA_mean": b.mean(),
        "mannwhitney_p": mannwhitneyu(a, b, alternative="two-sided").pvalue,
        "note": "unadjusted; lineage-confounded",
    })
stats = pd.DataFrame(stats)
stats.to_csv(SRC / "figure2_panelEF_stats.csv", index=False)

# ---------------------------------------------------------------------------
# MecC versus mecA contrast (exploratory; n=9)
# ---------------------------------------------------------------------------
mecc = pd.read_csv(RES / "mecc_vs_meca_metabolic_filtered_CORRECTED.tsv", sep="\t")
mecc = mecc.merge(names[["reaction", "reaction_name"]], on="reaction", how="left")
mecc["reaction_name"] = mecc["reaction_name"].fillna(mecc["reaction"].str.replace("meta_R_", "", regex=False))
sig = mecc[mecc.p_adjusted < 0.05].copy()
mec_c = sig[sig.odds_ratio > 1].sort_values("p_adjusted").head(8)
mec_a = sig[sig.odds_ratio < 1].sort_values("p_adjusted").head(8)
mec_c["direction"] = "MecC-enriched"
mec_a["direction"] = "MecA-enriched"
mecc_top = pd.concat([mec_c, mec_a], ignore_index=True)
mecc_top["short_name"] = mecc_top["reaction_name"].map(short_label)
MECC_SHORT = {
    "meta_R_ECOAH37": "3-HAD (C12:1, 6Z)",
    "meta_R_ECOAH36": "3-HAD (C14:2, 5Z/8Z)",
    "meta_R_ECOAH31": "3-HAD (C14:1, 5Z)",
    "meta_R_ECOAH28": "3-HAD (C12:1, 5Z)",
    "meta_R_ECOAH27": "3-HAD (C14:1, 7Z)",
    "meta_R_ECOAH23": "3-HAD (C6-acetyl)",
    "meta_R_ECOAH15": "3-HAD (C9)",
    "meta_R_ECOAH14": "3-HAD (C7)",
    "meta_R_LALDO3": "L-Lactaldehyde oxidoreductase",
    "meta_R_RHACOAR80": "3-HAD oxidoreductase",
    "meta_R_ECOAH3": "3-HAD (C8)",
    "meta_R_ECOAH6": "3-HAD (C14)",
    "meta_R_CTECOAI6": "Enoyl-CoA isomerase",
    "meta_R_ACACT6r_1": "ACAT (C12)",
    "meta_R_ECOAH5_1": "3-HAD (C12)",
    "meta_R_ACOAD5_1": "ACAD (C12)",
}
mecc_top["short_name"] = mecc_top.apply(
    lambda r: MECC_SHORT.get(r.reaction, r.short_name), axis=1
)
mecc_top.to_csv(SRC / "figure2_panelD_mecc.csv", index=False)

# ---------------------------------------------------------------------------
# Lineage distribution of the top 10 reactions in each direction
# ---------------------------------------------------------------------------
meta = pd.read_csv(ROOT / "figures" / "source_data" / "figure3_population_metadata_3699.csv")
meta["accession"] = meta["accession"].astype(str)
meta = meta.set_index("accession")
cc = meta["mlst_cc"].copy()
top_known = ["CC8", "CC5", "CC30", "CC45", "CC1", "CC15", "CC398", "CC22"]
meta["cc_group"] = np.where(meta["mlst_cc"].isna(), "Unassigned",
                            np.where(meta["mlst_cc"].isin(top_known), meta["mlst_cc"], "Other"))
rxn = pd.read_csv(RES / "reaction_presence_absence.tsv", sep="\t", index_col=0)
rxn.index = [re.search(r"(GC[AF]_\d+\.\d+)", str(x)).group(1) for x in rxn.index]
rxn = rxn[~rxn.index.duplicated(keep="first")]

sel = pd.concat([top.nsmallest(10, "panel_rank"), top[top.panel_rank.between(21, 30)]]).copy()
sel["panel_group"] = np.where(sel.panel_rank <= 10, "MRSA top 10", "MSSA top 10")
cc_cols = ["CC8", "CC5", "CC30", "CC45", "CC1", "CC15", "CC398", "CC22", "Other", "Unassigned"]
rows = []
for _, row in sel.iterrows():
    rid = row.reaction
    out = {"panel_group": row.panel_group, "reaction": rid,
           "reaction_name": row.reaction_name, "short_name": row.short_name}
    for col in cc_cols:
        idx = [i for i in meta.index[meta.cc_group == col] if i in rxn.index]
        out[col] = float(rxn.loc[idx, rid].mean() * 100) if idx else np.nan
    rows.append(out)
cc_df = pd.DataFrame(rows)
cc_df.to_csv(SRC / "figure2_panelC_cc_heatmap.csv", index=False)

print("wrote Figure 2 source tables")
print("significance:", int((div.p_adjusted < 0.05).sum()))
print(stats.to_string(index=False))
print("MecC top rows:", len(mecc_top), "CC heatmap rows:", len(cc_df))
print(cc_df[["panel_group", "short_name"]].to_string(index=False))
