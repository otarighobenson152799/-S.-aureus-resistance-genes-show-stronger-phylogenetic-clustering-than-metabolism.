library(caper)
library(ape)
library(phytools)

tree <- read.tree("results/veryfasttree_core414.nwk")
bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)
tree$tip.label <- bare(tree$tip.label)
tree$node.label <- NULL

# 1. Root FIRST
tree <- midpoint.root(tree)

# 2. Collapse internal zero-length branches
tree <- di2multi(tree, tol = 1e-8)

# 3. CRITICAL: patch remaining TERMINAL zero-length branches to 1e-8
zero_tips <- which(tree$edge.length == 0 & tree$edge[,2] <= length(tree$tip.label))
if (length(zero_tips) > 0) {
    tree$edge.length[zero_tips] <- 1e-8
    cat("Patched", length(zero_tips), "zero-length terminal branches to 1e-8\n")
}
cat("Remaining zero-length edges:", sum(tree$edge.length == 0), "\n")

amr <- read.delim("results/amrfinder_presence_absence_qc3699_bare.tsv",
                  row.names=1, check.names=FALSE)
common <- intersect(tree$tip.label, rownames(amr))
amr <- amr[common, , drop=FALSE]
tree <- keep.tip(tree, common)

results <- data.frame(gene=character(), D=numeric(),
                      p_random=numeric(), p_brownian=numeric(),
                      n_tips=integer(), n_pos=integer(),
                      stringsAsFactors=FALSE)

for (gene in colnames(amr)) {
    trait <- as.numeric(amr[, gene])
    n_pos <- sum(trait == 1, na.rm=TRUE)
    if (length(unique(trait[!is.na(trait)])) < 2) next
    if (n_pos < 10) next

    df <- data.frame(genome = rownames(amr), trait = trait,
                     stringsAsFactors=FALSE)

    call_str <- "phylo.d(data = df, phy = tree, names.col = genome, binvar = trait, permut = 100)"

    d <- tryCatch(
        eval(str2expression(call_str)),
        error = function(e) { cat("ERR", gene, ":", conditionMessage(e), "\n"); NULL }
    )

    if (is.null(d)) next

    results <- rbind(results, data.frame(
        gene=gene, D=d$DEstimate,
        p_random=d$Pval1, p_brownian=d$Pval0,
        n_tips=length(tree$tip.label), n_pos=n_pos,
        stringsAsFactors=FALSE))
    cat(sprintf("done: %-20s D=%7.3f\n", gene, d$DEstimate))
    flush.console()
}

write.table(results, "results/h4_fritz_purvis_D_amr.tsv",
            sep="\t", row.names=FALSE, quote=FALSE)
cat("\nwrote results/h4_fritz_purvis_D_amr.tsv\n")
print(results[order(results$D), ])
