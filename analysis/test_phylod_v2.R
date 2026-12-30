library(caper)
library(ape)

# Load tree
tree <- read.tree("results/veryfasttree_core414.nwk")
bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)
tree$tip.label <- bare(tree$tip.label)
tree$node.label <- NULL
tree <- multi2di(tree)

# Patch zero-length branches
if(any(is.na(tree$edge.length) | tree$edge.length <= 0)) {
    tree$edge.length[is.na(tree$edge.length) | tree$edge.length <= 0] <- 1e-6
}

# Load AMR matrix
amr <- read.delim("results/amrfinder_presence_absence_qc3699_bare.tsv",
                  row.names=1, check.names=FALSE)
common <- intersect(tree$tip.label, rownames(amr))
amr <- amr[common, , drop=FALSE]
tree <- keep.tip(tree, common)

# Test gene
gene <- "mecA"
trait <- as.numeric(amr[, gene])
df <- data.frame(genome = rownames(amr), trait = trait, stringsAsFactors=FALSE)

d <- phylo.d(data = df, phy = tree,
             names.col = genome, binvar = trait,
             permut = 20)

# Extract p-values from printed output
txt <- capture.output(print(d))

rand_line  <- grep("random", txt, ignore.case = TRUE, value = TRUE)
brown_line <- grep("Brownian", txt, ignore.case = TRUE, value = TRUE)
d_line     <- grep("Estimated D", txt, value = TRUE)

D_val <- NA_real_
p_random <- NA_real_
p_brownian <- NA_real_

if(length(d_line) > 0) {
    D_val <- suppressWarnings(as.numeric(sub(".*:[[:space:]]*", "", d_line[1])))
}

if(length(rand_line) > 0) {
    p_random <- suppressWarnings(as.numeric(sub(".*:[[:space:]]*", "", rand_line[1])))
}

if(length(brown_line) > 0) {
    p_brownian <- suppressWarnings(as.numeric(sub(".*:[[:space:]]*", "", brown_line[1])))
}

cat("\nExtracted values:\n")
cat("gene:", gene, "\n")
cat("D:", D_val, "\n")
cat("p_random:", p_random, "\n")
cat("p_brownian:", p_brownian, "\n")
