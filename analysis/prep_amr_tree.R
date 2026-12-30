#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ape); library(phytools)})
bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)

tree <- read.tree("results/veryfasttree_core414.nwk")
tree$tip.label <- bare(tree$tip.label); tree$node.label <- NULL
tree <- midpoint.root(tree)          # canonical order — do not change
tree <- di2multi(tree)
el <- tree$edge.length; el[is.na(el) | el <= 0] <- 1e-8; tree$edge.length <- el

mat <- read.delim("results/amrfinder_presence_absence_qc3699_bare.tsv",
                  row.names=1, check.names=FALSE)
rownames(mat) <- bare(rownames(mat))
mat <- mat[!duplicated(rownames(mat)), , drop=FALSE]
common <- intersect(tree$tip.label, rownames(mat))
tree <- keep.tip(tree, common)
mat <- as.matrix(mat[common, , drop=FALSE]); storage.mode(mat) <- "integer"

saveRDS(tree, "results/amr_tree_prepped.rds", compress=FALSE)
saveRDS(mat,  "results/amr_mat_prepped.rds",  compress=FALSE)
cat(sprintf("prepped: tips=%d genes=%d\n", nrow(mat), ncol(mat)))
