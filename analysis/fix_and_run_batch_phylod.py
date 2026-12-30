#!/usr/bin/env python3
import pandas as pd
import re

def extract_accession(gid):
    m = re.search(r'(GC[AF]_\d+\.\d+)', gid)
    return m.group(1) if m else gid

# 1. Load data
print("Loading reaction matrix...")
rxn_df = pd.read_csv('results/reaction_presence_absence.tsv', sep='\t', index_col=0)
rxn_df.index = [extract_accession(x) for x in rxn_df.index]
rxn_df = rxn_df[~rxn_df.index.duplicated(keep='first')]

print("Loading metabolic divergence results...")
mrsa_df = pd.read_csv('results/mrsa_vs_mssa_metabolic_filtered.tsv', sep='\t')
sig_mrsa = mrsa_df[(mrsa_df['p_adjusted'] < 0.05) & (mrsa_df['odds_ratio'] > 1)].sort_values('odds_ratio', ascending=False).head(20)
sig_mssa = mrsa_df[(mrsa_df['p_adjusted'] < 0.05) & (mrsa_df['odds_ratio'] < 1)].sort_values('odds_ratio', ascending=True).head(20)

top_reactions = list(sig_mrsa['reaction']) + list(sig_mssa['reaction'])
print(f"Selected {len(top_reactions)} reactions (20 MRSA-enriched + 20 MSSA-enriched)")

# 2. Extract subset for R
subset = rxn_df[top_reactions].copy()
subset.index.name = 'genome'
subset.to_csv('results/top40_reactions_subset.tsv', sep='\t')
print("Saved subset to results/top40_reactions_subset.tsv")

# 3. Write batch R script
r_code = """
library(caper)
library(ape)
library(phytools)

cat("Loading tree...\\n")
tree <- read.tree("results/veryfasttree_core414.nwk")
bare <- function(x) sub("^((GC[AF]_[0-9]+\\\\.[0-9]+)).*", "\\\\1", x)
tree$tip.label <- bare(tree$tip.label)
tree$node.label <- NULL
tree <- midpoint.root(tree)
tree <- multi2di(tree)
if(any(is.na(tree$edge.length) | tree$edge.length <= 0)) {
    tree$edge.length[is.na(tree$edge.length) | tree$edge.length <= 0] <- 1e-6
}

cat("Loading reaction data...\\n")
dat <- read.delim("results/top40_reactions_subset.tsv", row.names=1, check.names=FALSE)
common <- intersect(tree$tip.label, rownames(dat))
dat <- dat[common, , drop=FALSE]
tree <- keep.tip(tree, common)
cat(sprintf("Tree: %d tips, Data: %d genomes x %d reactions\\n", length(tree$tip.label), nrow(dat), ncol(dat)))

results <- data.frame(reaction=character(), n_pos=integer(), n_neg=integer(), D=numeric(), p_random=numeric(), p_brownian=numeric(), stringsAsFactors=FALSE)

for(col in colnames(dat)) {
    cat("Processing:", col, "\\n")
    trait <- as.numeric(dat[, col])
    if(sum(trait)==0 || sum(trait)==length(trait)) {
        cat("  Skipping (no variation)\\n")
        next
    }
    
    df <- data.frame(genome=rownames(dat), trait=trait, stringsAsFactors=FALSE)
    set.seed(42)
    d_obj <- tryCatch(phylo.d(data=df, phy=tree, names.col=genome, binvar=trait, permut=100), error=function(e) NULL)
    
    if(!is.null(d_obj)) {
        txt <- capture.output(print(d_obj))
        d_line <- grep("Estimated D", txt, value=TRUE)
        rand_line <- grep("random", txt, ignore.case=TRUE, value=TRUE)
        brown_line <- grep("Brownian", txt, ignore.case=TRUE, value=TRUE)
        
        D_val <- if(length(d_line)>0) as.numeric(sub(".*:[[:space:]]*", "", d_line[1])) else NA
        p_rand <- if(length(rand_line)>0) as.numeric(sub(".*:[[:space:]]*", "", rand_line[1])) else NA
        p_brown <- if(length(brown_line)>0) as.numeric(sub(".*:[[:space:]]*", "", brown_line[1])) else NA
        
        results <- rbind(results, data.frame(reaction=col, n_pos=sum(trait), n_neg=sum(trait==0), D=D_val, p_random=p_rand, p_brownian=p_brown, stringsAsFactors=FALSE))
    } else {
        cat("  ERROR in phylo.d\\n")
    }
}

write.table(results, "results/metabolic_reactions_phylo_signal_FIXED.tsv", sep="\\t", row.names=FALSE, quote=FALSE)
cat(sprintf("\\nDone! Processed %d reactions.\\n", nrow(results)))
"""

with open('results/batch_phylod.R', 'w') as f:
    f.write(r_code)

print("✓ Prepared results/batch_phylod.R")
print("\nRun this command:")
print("  Rscript results/batch_phylod.R")
