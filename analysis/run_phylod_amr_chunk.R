#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ape); library(phytools); library(caper)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 2) stop("usage: Rscript run_phylod_amr_chunk.R <gene_chunk> <out_tsv>")
chunk <- args[1]; outf <- args[2]
genes <- trimws(readLines(chunk)); genes <- genes[nzchar(genes)]

bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)
tree <- read.tree("results/veryfasttree_core414.nwk")
tree$tip.label <- bare(tree$tip.label); tree$node.label <- NULL
tree <- midpoint.root(tree)
tree <- di2multi(tree)
el <- tree$edge.length; el[is.na(el) | el <= 0] <- 1e-8; tree$edge.length <- el

mat <- read.delim("results/amrfinder_presence_absence_qc3699_bare.tsv", row.names=1, check.names=FALSE)
rownames(mat) <- bare(rownames(mat))
mat <- mat[!duplicated(rownames(mat)), , drop=FALSE]
common <- intersect(tree$tip.label, rownames(mat))
tree <- keep.tip(tree, common); mat <- mat[common, , drop=FALSE]
cat(sprintf("tips=%d genes_in_chunk=%d\n", length(common), length(genes)))

out <- data.frame()
for (g in genes) {
  if (!g %in% colnames(mat)) { cat("MISSING", g, "\n"); next }
  v <- as.integer(mat[[g]]); npos <- sum(v==1); nneg <- sum(v==0)
  if (npos < 10 || nneg < 10) {
    out <- rbind(out, data.frame(gene=g, D=NA_real_, p_random=NA_real_, p_brownian=NA_real_,
                                 n_tips=length(v), n_pos=npos))
    cat("SKIP", g, npos, "\n"); next
  }
  df <- data.frame(genome=rownames(mat), trait=v, stringsAsFactors=FALSE)
  set.seed(42)
  d <- tryCatch(eval(str2expression(
        "phylo.d(data=df, phy=tree, names.col=genome, binvar=trait, permut=1000)")),
        error=function(e){ cat("ERR", g, conditionMessage(e), "\n"); NULL })
  if (is.null(d)) next
  out <- rbind(out, data.frame(gene=g, D=d$DEstimate, p_random=d$Pval1,
                               p_brownian=d$Pval0, n_tips=length(v), n_pos=npos))
  cat("OK", g, signif(d$DEstimate,4), "\n")
}
write.table(out, outf, sep="\t", quote=FALSE, row.names=FALSE)
