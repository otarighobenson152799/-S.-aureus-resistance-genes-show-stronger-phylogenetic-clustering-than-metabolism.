#!/usr/bin/env Rscript
# Parallel corrected Fritz-Purvis D analysis for the 40 canonical reactions
# (selected by prevalence difference from the clean MRSA-vs-MSSA analysis).
# Matches the final AMR D tree preprocessing (midpoint root, di2multi,
# terminal zero-length patch). The earlier top-40 run used an unrooted tree.
library(caper)
library(ape)
library(phytools)
library(parallel)

set.seed(42)

tree <- read.tree("results/veryfasttree_core414.nwk")
bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)
tree$tip.label <- bare(tree$tip.label)
tree$node.label <- NULL
tree <- midpoint.root(tree)
tree <- di2multi(tree, tol = 1e-8)

zero_tips <- which(tree$edge.length == 0 & tree$edge[,2] <= length(tree$tip.label))
if (length(zero_tips) > 0) {
    tree$edge.length[zero_tips] <- 1e-8
    cat("Patched", length(zero_tips), "zero-length terminal branches to 1e-8\n")
}
cat("Remaining zero-length edges:", sum(tree$edge.length == 0), "\n")

dat <- read.delim("results/top40_reactions_subset_CORRECTED.tsv", row.names = 1,
                  check.names = FALSE)
common <- intersect(tree$tip.label, rownames(dat))
cat("Tree tips after pruning:", length(common), "\n")
dat <- dat[common, , drop = FALSE]
tree <- keep.tip(tree, common)

genes <- colnames(dat)

one_gene <- function(j) {
    col <- genes[j]
    trait <- as.numeric(dat[, col])
    if (sum(trait) == 0 || sum(trait) == length(trait)) {
        return(NULL)
    }
    df <- data.frame(genome = rownames(dat), trait = trait,
                     stringsAsFactors = FALSE)
    set.seed(42 + j)
    d_obj <- tryCatch(
        phylo.d(data = df, phy = tree, names.col = genome,
                binvar = trait, permut = 100),
        error = function(e) {
            cat("ERROR", col, ":", conditionMessage(e), "\n")
            NULL
        }
    )
    if (is.null(d_obj)) {
        return(NULL)
    }
    txt <- capture.output(print(d_obj))
    d_line <- grep("Estimated D", txt, value = TRUE)
    rand_line <- grep("random", txt, ignore.case = TRUE, value = TRUE)
    brown_line <- grep("Brownian", txt, ignore.case = TRUE, value = TRUE)
    D_val <- if (length(d_line) > 0) suppressWarnings(as.numeric(sub(".*:[[:space:]]*", "", d_line[1]))) else NA
    p_rand <- if (length(rand_line) > 0) suppressWarnings(as.numeric(sub(".*:[[:space:]]*", "", rand_line[1]))) else NA
    p_brown <- if (length(brown_line) > 0) suppressWarnings(as.numeric(sub(".*:[[:space:]]*", "", brown_line[1]))) else NA
    data.frame(
        reaction = col, n_pos = sum(trait == 1), n_neg = sum(trait == 0),
        D = D_val, p_random = p_rand, p_brownian = p_brown,
        stringsAsFactors = FALSE
    )
}

cat("Running", length(genes), "reactions on 8 cores...\n")
res <- mclapply(seq_along(genes), one_gene, mc.cores = 8, mc.preschedule = TRUE)
res <- do.call(rbind, res[!vapply(res, is.null, logical(1))])

write.table(res, "results/metabolic_reactions_phylo_signal_CORRECTED.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("wrote results/metabolic_reactions_phylo_signal_CORRECTED.tsv\n")
print(res[order(res$D), ])
