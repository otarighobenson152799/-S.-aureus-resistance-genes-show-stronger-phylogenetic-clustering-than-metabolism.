library(caper)
library(ape)

tree <- read.tree("results/veryfasttree_core414.nwk")
bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)
tree$tip.label <- bare(tree$tip.label)
tree$node.label <- NULL
tree <- multi2di(tree)

amr <- read.delim("results/amrfinder_presence_absence_qc3699_bare.tsv",
                  row.names=1, check.names=FALSE)
common <- intersect(tree$tip.label, rownames(amr))
amr <- amr[common, , drop=FALSE]
tree <- keep.tip(tree, common)

gene <- "mecA"
trait <- as.numeric(amr[, gene])
df <- data.frame(genome = rownames(amr), trait = trait, stringsAsFactors=FALSE)

cat("gene:", gene, "positives:", sum(trait == 1), "tips:", length(tree$tip.label), "\n")

d <- phylo.d(data = df, phy = tree,
             names.col = as.name("genome"),
             binvar = as.name("trait"),
             permut = 10)
print(d)
