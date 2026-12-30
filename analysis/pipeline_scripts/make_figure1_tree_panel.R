#!/usr/bin/env Rscript
# Figure 1 panel B: full 3,699-tip core-genome cladogram coloured by mecA/mecC.
# Tip colours only; no clade labels (major STs are not monophyletic in this tree).
suppressMessages({
  library(ggtree)
  library(ggplot2)
  library(ape)
  library(phytools)
  library(dplyr)
})

tree <- read.tree("results/veryfasttree_core414.nwk")
tree$tip.label <- sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", tree$tip.label)
tree$node.label <- NULL
tree <- midpoint.root(tree)
tree <- di2multi(tree, tol = 1e-8)
zt <- which(tree$edge.length == 0 & tree$edge[,2] <= length(tree$tip.label))
if (length(zt) > 0) tree$edge.length[zt] <- 1e-8

amr <- read.delim("results/amrfinder_presence_absence_qc3699_bare.tsv",
                  row.names = 1, check.names = FALSE)
ann <- data.frame(genome = rownames(amr), mecA = amr$mecA, mecC = amr$mecC,
                  stringsAsFactors = FALSE)
ann$group <- ifelse(ann$mecC == 1, "mecC-positive",
                    ifelse(ann$mecA == 1, "mecA-positive", "neither"))
ann$group <- factor(ann$group, levels = c("mecA-positive", "mecC-positive", "neither"))

p <- ggtree(tree, layout = "circular", branch.length = "none", size = 0.13) %<+% ann +
  geom_tippoint(aes(color = group, size = group)) +
  scale_color_manual(values = c("mecA-positive" = "#B2182B",
                                "mecC-positive" = "#7B3294",
                                "neither" = "#2166AC"),
                     labels = c("mecA-positive (n=1,690)",
                                "mecC-positive, mecA-negative (n=9)",
                                "neither mecA nor mecC (n=2,000)")) +
  scale_size_manual(values = c("mecA-positive" = 0.22,
                               "mecC-positive" = 1.0,
                               "neither" = 0.22), guide = "none") +
  theme_void() +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        legend.key.size = unit(0.3, "cm"),
        plot.margin = margin(0, 0, 0, 0))

ggsave("figures/source_data/figure1_panelB_tree.png", p,
       width = 7, height = 7.3, dpi = 600, bg = "white")
cat("wrote figures/source_data/figure1_panelB_tree.png\n")

# No-legend version for the figure panel; the mutually exclusive legend is
# drawn in the Python figure so that it can be set larger and kept in sync
# with the panel caption.
p_nolegend <- p + theme(legend.position = "none")
ggsave("figures/source_data/figure1_panelB_tree_nolegend.png", p_nolegend,
       width = 7, height = 7, dpi = 600, bg = "white")
cat("wrote figures/source_data/figure1_panelB_tree_nolegend.png\n")
