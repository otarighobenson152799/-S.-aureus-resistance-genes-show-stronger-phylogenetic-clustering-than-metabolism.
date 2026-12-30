library(caper)
library(ape)
library(phytools)
library(dplyr)

# Tree — same preprocessing as the AMR H4 run
tree <- read.tree("results/veryfasttree_core414.nwk")
bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)
tree$tip.label <- bare(tree$tip.label)
tree$node.label <- NULL
tree <- midpoint.root(tree)
tree <- di2multi(tree, tol=1e-8)
zero <- which(tree$edge.length == 0 & tree$edge[,2] <= length(tree$tip.label))
if (length(zero) > 0) tree$edge.length[zero] <- 1e-8

# CC-adjusted reaction matrix — genome x reaction (0/1)
rx <- read.delim("results/CC_adjusted_486_reactions.tsv", row.names=1, check.names=FALSE)
common <- intersect(tree$tip.label, rownames(rx))
rx <- rx[common, , drop=FALSE]
tree <- keep.tip(tree, common)

results <- data.frame(reaction=character(), D=numeric(),
                      p_random=numeric(), p_brownian=numeric(),
                      n_tips=integer(), n_pos=integer(),
                      stringsAsFactors=FALSE)

for (r in colnames(rx)) {
    trait <- as.numeric(rx[, r])
    n_pos <- sum(trait == 1, na.rm=TRUE)
    if (length(unique(trait[!is.na(trait)])) < 2) next
    if (n_pos < 10) next
    df <- data.frame(genome = rownames(rx), trait = trait, stringsAsFactors=FALSE)
    call_str <- "phylo.d(data = df, phy = tree, names.col = genome, binvar = trait, permut = 1000)"
    d <- tryCatch(eval(str2expression(call_str)),
                  error=function(e) { cat("ERR", r, conditionMessage(e), "\n"); NULL })
    if (is.null(d)) next
    results <- rbind(results, data.frame(reaction=r, D=d$DEstimate,
                                         p_random=d$Pval1, p_brownian=d$Pval0,
                                         n_tips=length(tree$tip.label), n_pos=n_pos))
    cat(sprintf("done: %-30s D=%7.3f\n", r, d$DEstimate)); flush.console()
}

write.table(results, "results/h4_fritz_purvis_D_reactions_cc.tsv",
            sep="\t", row.names=FALSE, quote=FALSE)
cat("wrote results/h4_fritz_purvis_D_reactions_cc.tsv\n")
