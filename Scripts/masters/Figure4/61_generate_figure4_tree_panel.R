#!/usr/bin/env Rscript
# Figure 4C: core-genome phylogeny with selected lineage, resistance and metabolic traits
suppressMessages({
  library(ggtree); library(ggtreeExtra); library(ggplot2); library(ape)
  library(phytools); library(dplyr); library(ggnewscale); library(viridis)
})
root <- Sys.getenv("SAUREUS_ROOT", unset = file.path(Sys.getenv("HOME"), "Documents", "s_aureus_large_scale"))
tree <- read.tree(file.path(root, "results/veryfasttree_core414.nwk"))
tree$tip.label <- sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", tree$tip.label)
tree$node.label <- NULL
tree <- midpoint.root(tree)
tree <- di2multi(tree, tol = 1e-8)
zt <- which(tree$edge.length == 0 & tree$edge[, 2] <= length(tree$tip.label))
if (length(zt) > 0) tree$edge.length[zt] <- 1e-8

ann <- read.csv(file.path(root, "figures/source_data/figure4_tree_annotations.csv"), check.names = FALSE)
# top 6 CCs + other/unassigned
top_cc <- ann %>% filter(!CC_group %in% c("Unassigned", "Other CC")) %>% count(CC_group, sort = TRUE) %>% slice_head(n = 6) %>% pull(CC_group)
ann$CC_group <- ifelse(ann$CC_group %in% top_cc, ann$CC_group, ifelse(ann$CC_group == "Unassigned", "Unassigned", "Other CC"))
# shorten SCCmec labels
ann$SCCmec_group <- gsub("SCCmec_type_", "", ann$SCCmec_group)
# normalize mec
ann$mec <- factor(ann$mec, levels = c("mecA-positive", "mecC-only", "neither"))

cc_colors <- c("CC8"="#0072B2","CC5"="#D55E00","CC45"="#009E73","CC30"="#CC79A7",
               "CC1"="#56B4E9","CC15"="#E69F00","Other CC"="#F0E442","Unassigned"="#332288")
scc_colors <- c("Not assigned"="#D9D9D9","IV(2B)"="#0072B2","II(2A)"="#D55E00",
                "V(5C2&5)"="#009E73","III(3A)"="#CC79A7","I(1B)"="#56B4E9",
                "V(5C2)"="#E69F00","Other SCCmec"="#332288")
mec_colors <- c("mecA-positive"="#D55E00","mecC-only"="#CC79A7","neither"="#0072B2")
bin_colors <- c("0"="#F2F2F2","1"="#009E73")

p <- ggtree(tree, layout = "rectangular", branch.length = "none", size = 0.10)
p <- p + geom_fruit(data = ann, geom = geom_tile, mapping = aes(y = genome, fill = CC_group),
                    width = 0.06, offset = 0.01, pwidth = 0.06, inherit.aes = FALSE) +
  scale_fill_manual(name = "Clonal complex", values = cc_colors, na.value = "#D9D9D9") +
  ggnewscale::new_scale_fill() +
  geom_fruit(data = ann, geom = geom_tile, mapping = aes(y = genome, fill = mec),
             width = 0.06, offset = 0.08, pwidth = 0.06, inherit.aes = FALSE) +
  scale_fill_manual(name = "mec status", values = mec_colors) +
  ggnewscale::new_scale_fill() +
  geom_fruit(data = ann, geom = geom_tile, mapping = aes(y = genome, fill = SCCmec_group),
             width = 0.06, offset = 0.15, pwidth = 0.06, inherit.aes = FALSE) +
  scale_fill_manual(name = "SCCmec", values = scc_colors, na.value = "#D9D9D9") +
  ggnewscale::new_scale_fill() +
  geom_fruit(data = ann, geom = geom_tile, mapping = aes(y = genome, fill = AMR_burden),
             width = 0.06, offset = 0.22, pwidth = 0.06, inherit.aes = FALSE) +
  scale_fill_viridis_c(name = "Additional acquired\nAMR genes", option = "viridis") +
  ggnewscale::new_scale_fill() +
  geom_fruit(data = ann, geom = geom_tile, mapping = aes(y = genome, fill = factor(NOX)),
             width = 0.06, offset = 0.29, pwidth = 0.06, inherit.aes = FALSE) +
  scale_fill_manual(name = "NOX", values = bin_colors, guide = "none") +
  ggnewscale::new_scale_fill() +
  geom_fruit(data = ann, geom = geom_tile, mapping = aes(y = genome, fill = factor(NADH10)),
             width = 0.06, offset = 0.36, pwidth = 0.06, inherit.aes = FALSE) +
  scale_fill_manual(name = "NADH10", values = bin_colors, guide = "none") +
  ggnewscale::new_scale_fill() +
  geom_fruit(data = ann, geom = geom_tile, mapping = aes(y = genome, fill = factor(MALLAC)),
             width = 0.06, offset = 0.43, pwidth = 0.06, inherit.aes = FALSE) +
  scale_fill_manual(name = "MALLAC", values = bin_colors, guide = "none") +
  theme_void() +
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.title = element_text(size = 11), legend.text = element_text(size = 10),
        plot.title = element_text(size = 18, face = "bold", hjust = 0),
        plot.margin = margin(10, 10, 10, 10))

p <- p + labs(title = "C  Core-genome phylogeny annotated with selected traits",
              caption = "Tracks (inner to outer): clonal complex, mec status, SCCmec type, additional acquired AMR genes, NOX, NADH10, MALLAC.\nGreen = present for the three reaction tracks; pale = absent. 3,699 tips; 566 no CC; 1,999 SCCmec Not assigned.") +
  theme(plot.title.position = "plot", plot.caption = element_text(size = 10.5, hjust = 0))
out <- file.path(root, "figures/main/Figure4C_phylogeny.png")
ggsave(out, p, width = 18, height = 18, dpi = 600, bg = "white", limitsize = FALSE)
ggsave(file.path(root, "figures/svg/Figure4C_phylogeny.svg"), p, width = 18, height = 18, bg = "white", limitsize = FALSE)
cat("wrote", out, "\n")
cat("CC groups:", paste(unique(ann$CC_group), collapse=", "), "\n")
cat("SCC groups:", paste(unique(ann$SCCmec_group), collapse=", "), "\n")
