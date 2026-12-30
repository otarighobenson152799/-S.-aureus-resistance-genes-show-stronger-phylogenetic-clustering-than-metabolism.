library(ggplot2)
library(ggtree)
library(ape)
library(dplyr)

tree <- read.tree("results/veryfasttree_core414.nwk")
bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)
tree$tip.label <- bare(tree$tip.label)
tree$node.label <- NULL

set.seed(42)
keep <- sample(tree$tip.label, 500)
tree_sub <- keep.tip(tree, keep)

j <- read.delim("results/genome_metadata_joined.tsv")
h1 <- readLines("results/h1_linked_resistance.txt")
h5 <- readLines("results/degraded_mrsa_true_blaZ_loss.txt")
mecc <- readLines("results/mecc_genomes_amrfinder.txt")
mecc_bare <- sapply(strsplit(mecc, "_"), function(x) paste(x[1:2], collapse="_"))

# IMPORTANT: first column = genome (matches tip labels), no rownames
ann <- j %>%
  filter(genome %in% tree_sub$tip.label) %>%
  mutate(H1 = genome %in% h1,
         H5 = genome %in% h5,
         MecC = genome %in% mecc_bare,
         ST = ifelse(ST %in% c("5","8","239","398","105","22","30","45"), ST, "Other")) %>%
  select(genome, ST, H1, H5, MecC) %>%
  as.data.frame()

cat("annotation rows:", nrow(ann), "tree tips:", length(tree_sub$tip.label), "\n")

# Attach via %<+% — then map ST directly
p <- ggtree(tree_sub, layout="circular", size=0.2) %<+% ann +
  geom_tippoint(aes(color=ST), size=1.5) +
  scale_color_manual(values=c("5"="#E41A1C","8"="#377EB8","239"="#4DAF4A",
                               "398"="#984EA3","105"="#FF7F00","22"="#FFFF33",
                               "30"="#A65628","45"="#F781BF","Other"="grey85")) +
  theme(legend.position="right") +
  labs(color="ST")

# Heatmap — gheatmap needs a matrix with rownames = tip labels
mat <- as.matrix(ann[, c("H1","H5","MecC")])
rownames(mat) <- ann$genome
p <- gheatmap(p, mat, offset=0.5, width=0.1, colnames=FALSE, color="white") +
  scale_fill_manual(values=c("FALSE"="white","TRUE"="steelblue"), name="Trait")

ggsave("manuscript/Figures/fig_phylogeny_annotated.pdf", p, width=12, height=12)
cat("wrote fig_phylogeny_annotated.pdf\n")
