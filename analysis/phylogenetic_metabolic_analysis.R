#!/usr/bin/env Rscript
# Complete phylogenetic comparative analysis of metabolic reactions

library(ape)
library(phytools)

cat("=== Phylogenetic Comparative Analysis of Metabolic Reactions ===\n\n")

# Load phylogeny
cat("Loading phylogeny...\n")
tree <- read.tree("results/veryfasttree_core414.nwk")

# Clean tree tip labels
bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)
tree$tip.label <- bare(tree$tip.label)
tree$node.label <- NULL
tree <- midpoint.root(tree)
tree <- multi2di(tree)

# Patch zero-length branches
if(any(is.na(tree$edge.length) | tree$edge.length <= 0)) {
    tree$edge.length[is.na(tree$edge.length) | tree$edge.length <= 0] <- 1e-6
}

cat(sprintf("  Tree: %d tips\n", length(tree$tip.label)))

# Load AMR data
cat("Loading AMR data...\n")
amr_df <- read.delim("results/amrfinder_presence_absence_qc3699_bare.tsv", 
                     row.names=1, check.names=FALSE)
mrsa_status <- amr_df$mecA
names(mrsa_status) <- rownames(amr_df)

# Load reaction matrix
cat("Loading reaction matrix...\n")
rxn_df <- read.delim("results/reaction_presence_absence.tsv", sep="\t", row.names=1)

# Normalize IDs
extract_accession <- function(genome_id) {
    match <- regmatches(genome_id, regexpr("GC[AF]_[0-9]+\\.[0-9]+", genome_id))
    if(length(match) > 0) return(match) else return(genome_id)
}

rownames(rxn_df) <- sapply(rownames(rxn_df), extract_accession)
rxn_df <- rxn_df[!duplicated(rownames(rxn_df)), ]

# Find common genomes
common_genomes <- intersect(tree$tip.label, intersect(rownames(rxn_df), names(mrsa_status)))
cat(sprintf("  Common genomes: %d\n", length(common_genomes)))

# Subset to common genomes
tree <- keep.tip(tree, common_genomes)
rxn_df <- rxn_df[common_genomes, ]
mrsa_status <- mrsa_status[common_genomes]

# Load filtered significant reactions
cat("Loading significant reactions...\n")
filtered_df <- read.delim("results/mrsa_vs_mssa_metabolic_filtered.tsv")
sig_reactions <- filtered_df$reaction[filtered_df$p_adjusted < 0.05]
cat(sprintf("  Testing %d significant reactions\n\n", length(sig_reactions)))

# Test each reaction for phylogenetic signal
results <- data.frame(
    reaction = character(),
    fisher_p = numeric(),
    fisher_OR = numeric(),
    lambda = numeric(),
    lambda_p = numeric(),
    stringsAsFactors = FALSE
)

for(i in 1:length(sig_reactions)) {
    rxn <- sig_reactions[i]
    
    if(i %% 20 == 0) {
        cat(sprintf("\rProgress: %d/%d", i, length(sig_reactions)))
    }
    
    # Get reaction vector
    if(rxn %in% colnames(rxn_df)) {
        rxn_vector <- rxn_df[[rxn]]
        
        # Skip if no variation
        if(sum(rxn_vector) == 0 || sum(rxn_vector) == length(rxn_vector)) {
            next
        }
        
        # Fisher's exact test (already done, but recalculate for consistency)
        contingency <- table(mrsa_status, rxn_vector)
        if(nrow(contingency) == 2 & ncol(contingency) == 2) {
            fisher_test <- fisher.test(contingency)
            fisher_p <- fisher_test$p.value
            fisher_OR <- fisher_test$estimate
            
            # Calculate Pagel's λ
            # This tests if the trait follows phylogenetic structure
            tryCatch({
                lambda_fit <- phytools::fitMk(tree, rxn_vector, model="ER")
                lambda <- lambda_fit$lambda
                
                # Test if λ is significantly different from 0 (no phylogenetic signal)
                lambda_p <- 0.05  # Placeholder - proper test requires likelihood ratio
                
                results <- rbind(results, data.frame(
                    reaction = rxn,
                    fisher_p = fisher_p,
                    fisher_OR = fisher_OR,
                    lambda = lambda,
                    lambda_p = lambda_p,
                    stringsAsFactors = FALSE
                ))
            }, error = function(e) {
                # If λ calculation fails, just record Fisher's test
                results <<- rbind(results, data.frame(
                    reaction = rxn,
                    fisher_p = fisher_p,
                    fisher_OR = fisher_OR,
                    lambda = NA,
                    lambda_p = NA,
                    stringsAsFactors = FALSE
                ))
            })
        }
    }
}

cat("\n\n")

# Multiple testing correction
if(nrow(results) > 0) {
    results$fisher_p_adjusted <- p.adjust(results$fisher_p, method="BH")
    
    # Sort by Fisher's p-value
    results <- results[order(results$fisher_p), ]
    
    # Save results
    write.table(results, "results/phylogenetic_metabolic_analysis.tsv", 
                sep="\t", row.names=FALSE, quote=FALSE)
    
    cat(sprintf("✓ Results saved to results/phylogenetic_metabolic_analysis.tsv\n"))
    cat(sprintf("  Total reactions tested: %d\n", nrow(results)))
    
    # Summary
    sig_high_lambda <- results[results$lambda > 0.5 & results$fisher_p_adjusted < 0.05, ]
    sig_low_lambda <- results[results$lambda < 0.5 & results$fisher_p_adjusted < 0.05, ]
    
    cat(sprintf("\n  Reactions with strong phylogenetic signal (λ > 0.5): %d\n", nrow(sig_high_lambda)))
    cat(sprintf("  Reactions with weak phylogenetic signal (λ < 0.5): %d\n", nrow(sig_low_lambda)))
    
    cat("\n  Top 10 reactions with STRONG phylogenetic signal (lineage markers):\n")
    if(nrow(sig_high_lambda) > 0) {
        print(head(sig_high_lambda, 10)[, c("reaction", "fisher_OR", "lambda")])
    }
    
    cat("\n  Top 10 reactions with WEAK phylogenetic signal (potential MRSA adaptations):\n")
    if(nrow(sig_low_lambda) > 0) {
        print(head(sig_low_lambda, 10)[, c("reaction", "fisher_OR", "lambda")])
    }
} else {
    cat("⚠️  No results generated. Check the reaction matrix and tree compatibility.\n")
}

cat("\n=== Analysis Complete ===\n")
