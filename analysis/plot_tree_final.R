library(ggplot2)
library(ggtree)
library(ape)
library(dplyr)
library(phytools)

# ---- 1. Load tree and normalize tip labels ----
tree <- read.tree("results/veryfasttree_core414.nwk")
bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)
tree$tip.label <- bare(tree$tip.label)
tree$node.label <- NULL

# ---- 2. Root at midpoint ----
tree <- midpoint.root(tree)

# ---- 3. Drop long-branch outliers (> 10x median) ----
tip_bl <- setNames(
  tree$edge.length[tree$edge[,2] <= length(tree$tip.label)],
  tree$tip.label[tree$edge[,2][tree$edge[,2] <= length(tree$tip.label)]]
)
med <- median(tip_bl, na.rm=TRUE)
outliers <- names(tip_bl)[tip_bl > 10 * med]
cat("tip branch median:", med, "\n")
cat("outlier tips dropped:", length(outliers), "\n")
if (length(outliers) > 0) tree <- drop.tip(tree, outliers)

# ---- 4. Square-root transform branch lengths (compress skew) ----
tree$edge.length <- sqrt(tree$edge.length)
cat("branch length ratio after sqrt transform:",
    round(max(tree$edge.length) / min(tree$edge.length[tree$edge.length > 0]), 1), "\n")

# ---- 5. Subsample to 500 tips for readability ----
set.seed(42)
keep <- sample(tree$tip.label, min(500, length(tree$tip.label)))
tree_sub <- keep.tip(tree, keep)

# ---- 6. Load metadata ----
j <- read.delim("results/genome_metadata_joined.tsv")
h1 <- readLines("results/h1_linked_resistance.txt")
h5 <- readLines("results/degraded_mrsa_true_blaZ_loss.txt")
mecc <- readLines("results/mecc_genomes_amrfinder.txt")
mecc_bare <- sapply(strsplit(mecc, "_"), function(x) paste(x[1:2], collapse="_"))

ann <- j %>%
  filter(genome %in% tree_sub$tip.label) %>%
  mutate(H1 = genome %in% h1,
         H5 = genome %in% h5,
         MecC = genome %in% mecc_bare,
         ST = ifelse(ST %in% c("5","8","239","398","105","22","30","45"), ST, "Other")) %>%
  select(genome, ST, H1, H5, MecC) %>%
  as.data.frame()

cat("annotation rows:", nrow(ann), "tree tips:", length(tree_sub$tip.label), "\n")

# ---- 7. Plot — rectangular layout with xlim crop ----
p <- ggtree(tree_sub, layout="rectangular", size=0.15) %<+% ann +
  geom_tippoint(aes(color=ST), size=0.8) +
  scale_color_manual(values=c("5"="#E41A1C","8"="#377EB8","239"="#4DAF4A",
                               "398"="#984EA3","105"="#FF7F00","22"="#FFFF33",
                               "30"="#A65628","45"="#F781BF","Other"="grey85")) +
  theme(legend.position="right",
        axis.text.y=element_blank(),
        axis.ticks.y=element_blank()) +
  labs(color="ST")

# ---- 8. Heatmap rings for H1/H5/MecC ----
mat <- as.matrix(ann[, c("H1","H5","MecC")])
rownames(mat) <- ann$genome
p <- gheatmap(p, mat, offset=0.05, width=0.08, colnames=FALSE, color="white") +
  scale_fill_manual(values=c("FALSE"="white","TRUE"="steelblue"), name="Trait")

# ---- 9. Save ----
ggsave("manuscript/Figures/fig_phylogeny_annotated.pdf", p, width=14, height=14)
cat("wrote manuscript/Figures/fig_phylogeny_annotated.pdf\n")
