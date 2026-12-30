#!/usr/bin/env python3
"""Prepare data for the lineage-adjusted Figure 2 revision."""
from pathlib import Path
import re

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5]))
RES = ROOT / "results"
SRC = ROOT / "figures" / "source_data"

adj = pd.read_csv(RES / "metabolic_CC_adjusted_association.tsv", sep="\t")
un = pd.read_csv(RES / "mrsa_vs_mssa_metabolic_filtered_CORRECTED.tsv", sep="\t")
div = pd.read_csv(SRC / "figure2_panelA_divergence.csv")
top = pd.read_csv(SRC / "figure2_panelB_top40.csv")
fdf = pd.read_csv(SRC / "figure2_panelEF_network_growth.csv")
meta = pd.read_csv(SRC / "figure3_population_metadata_3699.csv")
rxn = pd.read_csv(RES / "reaction_presence_absence.tsv", sep="\t", index_col=0)
rxn.index = [re.search(r"(GC[AF]_\d+\.\d+)", str(x)).group(1) for x in rxn.index]
rxn = rxn[~rxn.index.duplicated(keep="first")]

# ---------------------------------------------------------------------------
# A: CC-adjusted reaction associations
# ---------------------------------------------------------------------------
a = adj.merge(div[["reaction", "reaction_name"]], on="reaction", how="left")
a["reaction_name"] = a.reaction_name.fillna(a.reaction.str.replace("meta_R_", "", regex=False))
a["log2_or"] = np.log2(a.MH_odds_ratio.replace([0, np.inf], np.nan))
a.to_csv(SRC / "figure2_panelA_cc_adjusted.csv", index=False)

# ---------------------------------------------------------------------------
# B: functional classes of CC-adjusted significant reactions (name-based)
# ---------------------------------------------------------------------------
un = un.merge(div[["reaction", "reaction_name"]], on="reaction", how="left")
un["reaction_name"] = un.reaction_name.fillna(un.reaction.str.replace("meta_R_", "", regex=False))
def classify(s):
    x = str(s).lower()
    if re.search(r"transport|symport|antiport|periplasm|uptake|export|efflux|diffusion|permease|abc|mfs|tcdb|sodium|proton|phosphate|sulfate|iron|zinc|manganese|magnesium|calcium|potassium|selenite", x):
        return "Transport"
    if re.search(r"dehydrogenase|oxidase|reductase|oxidoreductase|atp synthase|cytochrome|quinol|menaquinone|ubiquinone|ferredoxin|hydrogenase|oxygenase|peroxidase|catalase|hydrogen sulfide|thiosulfate|nitrate|nitrite|fumarate|succinate|nadh|nadph", x):
        return "Energy / redox"
    if re.search(r"nucleotide|nucleoside|purine|pyrimidine|gmp|amp|udp|utp|ctp|atp|dutp|folate|dihydrofolate|thymidylate|kinase|nucleosidase|nucleotidase|xanthine|hypoxanthine|adenine|guanine|uracil|cytosine|thymine|orotate|dihydroorotate|carbamoyl", x):
        return "Nucleotide / folate"
    if re.search(r"amino acid|alanine|arginine|asparagine|aspartate|cysteine|glutamate|glutamine|glycine|histidine|isoleucine|leucine|lysine|methionine|phenylalanine|proline|serine|threonine|tryptophan|tyrosine|valine|peptide|dipeptide|transaminase|aminotransferase|deaminase|aminopeptidase|arginase|agmatinase|creatinase|adenosylhomocysteinase|aminoacetaldehyde|acetamidobutyrate|n-acetylornithine|methylthiobutyrate|deoxyribosylhomocysteinase|alas|aaan|amidase|a6pag2|prephenate", x):
        return "Amino acid / peptide"
    if re.search(r"glucose|fructose|mannose|galactose|lactose|maltose|sucrose|ribose|xylose|arabinose|glycolysis|pyruvate|lactate|acetate|citrate|malate|succinate|fumarate|glyoxylate|carbohydrate|sugar|gluconate|aconitase|ribokinase|cellulose|inositol|glycosyl|maltodextrin|maltotetraose|maltopentaose|maltohexaose|ribulose|sedoheptulose|xylulose|phosphoketolase|trehalose|trep|galt2|glcat2|galmr|ascorbate", x):
        return "Carbohydrate / central carbon"
    if re.search(r"fatty acid|fatty-acid|lipid|phosphatid|diacylglycerol|acyl-coa|acyl coa|cardiolipin|glycerol|isoprenoid|terpenoid|sterol|undecaprenyl|murein|acyl|butyryl|octanoyl|decanoyl|tetradec|dodecanoyl|palmitoyl|myristoyl|thioesterase|carnityl|isobutyryl|levulinate", x):
        return "Lipid / cell envelope"
    if re.search(r"folate|thiamine|nicotinate|riboflavin|biotin|pantothenate|pyridoxal|pyridoxine|cobalamin|heme|coenzyme|nad|fad|quinone|menaquinone|ubiquinone|vitamin|porphyrin|siderophore|enterobactin|pyoverdine|fe\(iii\)|hydroxamate|glutathione|formaldehyde|formylglutathione|s-formyl|coat", x):
        return "Cofactor / vitamin"
    if re.search(r"peptidoglycan|teichoic|cell wall|capsule|udp-n-acetylmuramoyl|udp-n-acetylmuramate|n-acetylmuramate|transglycosylase|d-alanyl|d-alanine", x):
        return "Cell envelope"
    if re.search(r"oxalocrotonate|muconate|protocatechuate|hydroxybenzoate|catechol|benzoate|phenylacetate|homogentisate|isochorismatase|hydroxymuconate|3-oxoadipate|3-oxoadipyl|benzoyl|aromatic|xylene|toluene", x):
        return "Aromatic / other degradation"
    if re.search(r"hydrolase|dehydratase|hydratase|isomerase|decarboxylase|aldolase|lyase|transferase|synthase|thiolase|transacylase|mutase|epimerase|racemase|phosphatase|lactonase|carboxypeptidase", x):
        return "Other / mixed"
    return "Unassigned"

un["category"] = un.reaction_name.map(classify)
adj_sig = adj[adj.direction.isin(["MRSA-enriched", "MSSA-enriched"])].merge(
    un[["reaction", "reaction_name", "category"]], on="reaction", how="left")
adj_sig.to_csv(SRC / "figure2_panelB_cc_significant_categories.csv", index=False)
cat = (adj_sig.groupby(["category", "direction"]).size().unstack(fill_value=0)
       .rename(columns={"MRSA-enriched": "MRSA", "MSSA-enriched": "MSSA"}))
cat["total"] = cat.sum(axis=1)
cat = cat.sort_values("total", ascending=False).reset_index()
cat.to_csv(SRC / "figure2_panelB_functional_classes.csv", index=False)

# ---------------------------------------------------------------------------
# C: within-CC MRSA-MSSA differences for the top 10 + top 10 unadjusted reactions
# ---------------------------------------------------------------------------
meta["accession"] = meta["accession"].astype(str)
meta = meta.set_index("accession")
amr = pd.read_csv(RES / "amrfinder_presence_absence_qc3699_bare.tsv", sep="\t", index_col=0)
meta["group"] = np.where(((amr.mecA == 1) | (amr.mecC == 1)).reindex(meta.index).values, "MRSA", "MSSA")
sel = pd.concat([top.nsmallest(10, "panel_rank"), top[top.panel_rank.between(21, 30)]]).copy()
sel["panel_group"] = np.where(sel.panel_rank <= 10, "MRSA top 10", "MSSA top 10")
ccs = ["CC8", "CC5", "CC1", "CC398", "CC22", "CC59", "CC45", "CC30"]
cc_counts = []
for c in ccs:
    idx = meta.index[meta.mlst_cc == c]
    idx = [i for i in idx if i in rxn.index]
    cc_counts.append({"cc": c, "n": len(idx),
                      "MRSA": int((meta.loc[idx, "group"] == "MRSA").sum()),
                      "MSSA": int((meta.loc[idx, "group"] == "MSSA").sum())})
cc_counts = pd.DataFrame(cc_counts)
cc_counts.to_csv(SRC / "figure2_panelC_cc_counts.csv", index=False)
rows = []
for _, r in sel.iterrows():
    out = {"panel_group": r.panel_group, "reaction": r.reaction,
           "reaction_name": r.reaction_name, "short_name": r.short_name}
    for c in ccs:
        idx = [i for i in meta.index[meta.mlst_cc == c] if i in rxn.index]
        m = [i for i in idx if meta.loc[i, "group"] == "MRSA"]
        s = [i for i in idx if meta.loc[i, "group"] == "MSSA"]
        out[c] = float((rxn.loc[m, r.reaction].mean() - rxn.loc[s, r.reaction].mean()) * 100)
    m = [i for i in meta.index if meta.loc[i, "group"] == "MRSA"]
    s = [i for i in meta.index if meta.loc[i, "group"] == "MSSA"]
    out["All"] = float((rxn.loc[m, r.reaction].mean() - rxn.loc[s, r.reaction].mean()) * 100)
    rows.append(out)
within = pd.DataFrame(rows)
within.to_csv(SRC / "figure2_panelC_within_cc.csv", index=False)

# ---------------------------------------------------------------------------
# D/E: effect sizes, bootstrap CIs and CC-fixed-effects models
# ---------------------------------------------------------------------------
fdf["cc"] = meta["mlst_cc"].reindex(fdf.genome).values
fdf["cc_assigned"] = fdf["cc"].notna()
rng = np.random.default_rng(42)

def stats_for(col):
    a = fdf.loc[fdf.group == "MRSA", col].dropna().to_numpy()
    b = fdf.loc[fdf.group == "MSSA", col].dropna().to_numpy()
    md = float(np.median(a) - np.median(b))
    boots = np.array([np.median(rng.choice(a, len(a), replace=True)) -
                      np.median(rng.choice(b, len(b), replace=True)) for _ in range(5000)])
    u = mannwhitneyu(a, b, alternative="two-sided").statistic
    cliff = float(2 * u / (len(a) * len(b)) - 1)
    diff = float(a.mean() - b.mean())
    se = np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
    from scipy.stats import t
    df = ((a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b)) ** 2 /
          ((a.var(ddof=1) / len(a)) ** 2 / (len(a) - 1) + (b.var(ddof=1) / len(b)) ** 2 / (len(b) - 1)))
    ci = (diff - t.ppf(0.975, df) * se, diff + t.ppf(0.975, df) * se)
    d = fdf[fdf.cc_assigned]
    mod = smf.ols(f"{col} ~ C(group) + C(cc)", data=d).fit()
    coef = mod.params["C(group)[T.MSSA]"]
    lo, hi = mod.conf_int().loc["C(group)[T.MSSA]"]
    p = mod.pvalues["C(group)[T.MSSA]"]
    return {
        "variable": col,
        "MRSA_median": float(np.median(a)), "MSSA_median": float(np.median(b)),
        "median_diff": md,
        "median_diff_ci_low": float(np.percentile(boots, 2.5)),
        "median_diff_ci_high": float(np.percentile(boots, 97.5)),
        "mean_diff": diff, "mean_diff_ci_low": float(ci[0]), "mean_diff_ci_high": float(ci[1]),
        "cliffs_delta": cliff,
        "CC_adjusted_MRSA_minus_MSSA": float(-coef),
        "CC_adjusted_ci_low": float(-hi), "CC_adjusted_ci_high": float(-lo),
        "CC_adjusted_p": float(p),
    }

repertoire = pd.DataFrame([stats_for("n_reactions")])
repertoire.to_csv(SRC / "figure2_panelD_repertoire_stats.csv", index=False)
growth = pd.DataFrame([stats_for("growth"), stats_for("growth_lactate")])
growth.insert(1, "condition", ["Glucose", "Lactate"])
growth.to_csv(SRC / "figure2_panelE_growth_stats.csv", index=False)

flow = pd.read_csv(RES / "metabolic_CC_adjustment_flow.tsv", sep="\t")
flow.to_csv(SRC / "figure2_panelF_flow.csv", index=False)

print("A adjusted rows", len(a), "testable", int(a.MH_p_adjusted.notna().sum()))
print(cat.to_string(index=False))
print(cc_counts.to_string(index=False))
print(repertoire.to_string(index=False))
print(growth.to_string(index=False))
print(flow.to_string(index=False))
