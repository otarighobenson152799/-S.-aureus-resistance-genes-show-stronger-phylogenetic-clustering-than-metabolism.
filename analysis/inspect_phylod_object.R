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

# Test one gene
gene <- "mecA"
trait <- as.numeric(amr[, gene])
df <- data.frame(genome = rownames(amr), trait = trait, stringsAsFactors=FALSE)

d <- phylo.d(data = df, phy = tree,
             names.col = genome, binvar = trait,
             permut = 20)

cat("\n===== OBJECT CLASS =====\n")
print(class(d))

cat("\n===== OBJECT NAMES =====\n")
print(names(d))

cat("\n===== OBJECT STRUCTURE =====\n")
str(d)

cat("\n===== UNLISTED OBJECT =====\n")
print(unlist(d))
