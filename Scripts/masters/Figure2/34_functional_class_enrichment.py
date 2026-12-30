#!/usr/bin/env python3
"""Functional-class enrichment of the CC-adjusted Figure 2 reactions vs testable background."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.proportion import proportion_confint
from statsmodels.stats.contingency_tables import Table2x2

ROOT = Path(__import__("os").environ.get("SAUREUS_ROOT", Path(__file__).resolve().parents[5])); SRC = ROOT / "figures" / "source_data"

a = pd.read_csv(SRC / "figure2_panelA_cc_adjusted.csv")
# testable only
t = a[a.MH_p_adjusted.notna()].copy()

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

t["category"] = t.reaction_name.map(classify)
t["sig"] = t.MH_p_adjusted < 0.05
total_sig = int(t.sig.sum())
rows = []
for cat, g in t.groupby("category"):
    n = len(g); s = int(g.sig.sum()); non = n - s
    sig_out = total_sig - s; nonsig_out = (len(t) - total_sig) - non
    table = [[s, non], [sig_out, nonsig_out]]
    tab = Table2x2(table)
    or_, lo, hi = tab.oddsratio, tab.oddsratio_confint()[0], tab.oddsratio_confint()[1]
    p = fisher_exact(table, alternative="two-sided").pvalue
    ci = proportion_confint(s, n, alpha=0.05, method="wilson")
    rows.append({"category": cat, "n_tested": n, "n_significant": s,
                 "MRSA": int(((g.direction == "MRSA-enriched") & g.sig).sum()),
                 "MSSA": int(((g.direction == "MSSA-enriched") & g.sig).sum()),
                 "proportion_significant": s / n if n else np.nan,
                 "prop_ci_low": ci[0], "prop_ci_high": ci[1],
                 "fisher_or": or_, "or_ci_low": lo, "or_ci_high": hi, "fisher_p": p})
res = pd.DataFrame(rows)
# BH over categories
p = res.fisher_p.values; order = np.argsort(p); adj = p[order] * len(p) / np.arange(1, len(p) + 1)
adj = np.minimum.accumulate(adj[::-1])[::-1]; adj = np.minimum(adj, 1.0)
res["fisher_p_adjusted"] = np.empty(len(res)); res.loc[order, "fisher_p_adjusted"] = adj
res = res.sort_values("n_significant", ascending=False)
res.to_csv(SRC / "figure2_panelB_enrichment.csv", index=False)
t[["reaction", "reaction_name", "category", "MH_p_adjusted", "direction", "sig"]].to_csv(SRC / "figure2_panelB_tested_categories.csv", index=False)
print("tested", len(t), "significant", total_sig, "background", total_sig/len(t))
print(res.to_string(index=False))
