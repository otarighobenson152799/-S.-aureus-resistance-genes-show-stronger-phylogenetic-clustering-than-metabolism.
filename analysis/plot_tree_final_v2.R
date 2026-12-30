library(ggplot2)
library(ggtree)
library(ape)
library(dplyr)
library(ggnewscale)
library(phytools)
library(tidyr)

# ---- 1. Load tree ----
tree <- read.tree("results/veryfasttree_core414.nwk")
bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)
tree$tip.label <- bare(tree$tip.label)
tree$node.label <- NULL
tree <- midpoint.root(tree)

# Drop long-branch outliers
tip_bl <- setNames(
  tree$edge.length[tree$edge[,2] <= length(tree$tip.label)],
  tree$tip.label[tree$edge[,2][tree$edge[,2] <= length(tree$tip.label)]]
)
outliers <- names(tip_bl)[tip_bl > 10 * median(tip_bl, na.rm=TRUE)]
if (length(outliers) > 0) tree <- drop.tip(tree, outliers)

# Square-root transform
tree$edge.length <- sqrt(tree$edge.length)

# Subsample to 500
set.seed(42)
keep <- sample(tree$tip.label, min(500, length(tree$tip.label)))
tree_sub <- keep.tip(tree, keep)

# ---- 2. Load metadata ----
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
         ST = ifelse(ST %in% c("5","8","239","398","105","22","30","45"), ST, "Other"),
         country = ifelse(country == "", "unknown", country)) %>%
  select(genome, ST, country, H1, H5, MecC) %>%
  as.data.frame()

# ---- 3. Plot — rectangular with tip labels and clade labels ----
p <- ggtree(tree_sub, layout="rectangular", size=0.15) %<+% ann +
  geom_tippoint(aes(color=ST), size=0.8) +
  scale_color_manual(values=c("5"="#E41A1C","8"="#377EB8","239"="#4DAF4A",
                               "398"="#984EA3","105"="#FF7F00","22"="#FFFF33",
                               "30"="#A65628","45"="#F781BF","Other"="grey85")) +
  theme(legend.position="right",
        axis.text.y=element_blank(),
        axis.ticks.y=element_blank()) +
  labs(color="ST")

# ---- 4. Add clade labels for major STs ----
# Get the MRCA node for each major ST and label it
for (st in c("5","8","239","398","105","22","30","45")) {
  tips <- ann$genome[ann$ST == st]
  if (length(tips) < 5) next
  mrca <- getMRCA(tree_sub, tips)
  if (!is.null(mrca)) {
    p <- p + geom_cladelab(node=mrca, label=paste0("ST", st),
                           align=TRUE, offset=0.05,
                           textcolor="#333333", barsize=1.5,
                           fontsize=3)
  }
}

# ---- 5. Heatmap rings — H1, H5, MecC, and country ----
# Country as a color strip (separate from binary rings)
mat <- as.matrix(ann[, c("H1","H5","MecC")])
rownames(mat) <- ann$genome

p <- gheatmap(p, mat, offset=0.02, width=0.06, colnames=TRUE, color="white",
              font.size=2) +
  scale_fill_manual(values=c("FALSE"="white","TRUE"="steelblue"), name="Trait")

# ---- 6. Country color strip ----
# Use ggtree's %<+% and geom_tippoint with country color as a separate strip
p <- p + new_scale_color() +
  geom_tippoint(aes(color=country), size=0.5, alpha=0.6, shape=15) +
  scale_color_manual(values=colorRampPalette(
    c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00","#FFFF33",
      "#A65628","#F781BF","#999999"))(length(unique(ann$country))),
    name="Country") +
  theme(legend.position="right")

# ---- 7. Save ----
ggsave("manuscript/Figures/fig_phylogeny_annotated.pdf", p, width=16, height=16)
cat("wrote manuscript/Figures/fig_phylogeny_annotated.pdf\n")
