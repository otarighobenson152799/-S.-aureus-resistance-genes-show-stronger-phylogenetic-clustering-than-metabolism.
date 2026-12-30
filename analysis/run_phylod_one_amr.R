#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ape); library(caper)})
a <- commandArgs(trailingOnly=TRUE)
g <- a[1]; outf <- a[2]
perms <- if (length(a) >= 3) as.integer(a[3]) else 1000L

tree <- readRDS("results/amr_tree_prepped.rds")
mat  <- readRDS("results/amr_mat_prepped.rds")
if (!g %in% colnames(mat)) stop("missing gene: ", g)

v <- as.integer(mat[, g]); npos <- sum(v == 1L); nneg <- sum(v == 0L)
if (npos < 10 || nneg < 10) {
  out <- data.frame(gene=g, D=NA_real_, p_random=NA_real_, p_brownian=NA_real_,
                    n_tips=length(v), n_pos=npos)
  cat("SKIP", g, npos, "\n")
} else {
  df <- data.frame(genome=rownames(mat), trait=v, stringsAsFactors=FALSE)
  set.seed(42)
  d <- eval(str2expression(sprintf(
    "phylo.d(data=df, phy=tree, names.col=genome, binvar=trait, permut=%d)", perms)))
  out <- data.frame(gene=g, D=d$DEstimate, p_random=d$Pval1,
                    p_brownian=d$Pval0, n_tips=length(v), n_pos=npos)
  cat("OK", g, signif(out$D, 4), "\n")
}
write.table(out, outf, sep="\t", quote=FALSE, row.names=FALSE)
