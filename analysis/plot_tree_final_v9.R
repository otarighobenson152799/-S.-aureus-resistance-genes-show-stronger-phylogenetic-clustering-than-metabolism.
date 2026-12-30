library(ggplot2)
library(ggtree)
library(ggtreeExtra)
library(ape)
library(dplyr)
library(phytools)
library(ggnewscale)

tree <- read.tree("results/veryfasttree_core414.nwk")
bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)
tree$tip.label <- bare(tree$tip.label)
tree$node.label <- NULL
tree <- midpoint.root(tree)

tip_bl <- setNames(
  tree$edge.length[tree$edge[,2] <= length(tree$tip.label)],
  tree$tip.label[tree$edge[,2][tree$edge[,2] <= length(tree$tip.label)]]
)
outliers <- names(tip_bl)[tip_bl > 10 * median(tip_bl, na.rm=TRUE)]
if (length(outliers) > 0) tree <- drop.tip(tree, outliers)
tree$edge.length <- sqrt(tree$edge.length)

set.seed(42)
keep <- sample(tree$tip.label, min(500, length(tree$tip.label)))
tree_sub <- keep.tip(tree, keep)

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
         region = case_when(
           country %in% c("Norway","Germany","Italy","Netherlands","United Kingdom",
                          "Ireland","France","Switzerland","Denmark","Poland","Bulgaria",
                          "Portugal","Belgium","Spain","Lithuania") ~ "Europe",
           country %in% c("United States","Canada") ~ "North America",
           country %in% c("China","Japan","South Korea","Taiwan","Thailand","Nepal",
                          "India","Pakistan") ~ "Asia",
           country %in% c("Kenya","Nigeria","Sierra Leone","Gabon") ~ "Africa",
           country %in% c("Brazil","Suriname","Argentina","Colombia") ~ "South America",
           country == "Australia" ~ "Oceania",
           TRUE ~ "Other")) %>%
  select(genome, ST, region, H1, H5, MecC) %>%
  as.data.frame()

# ---- Base tree ----
p <- ggtree(tree_sub, layout="rectangular", size=0.15) %<+% ann +
  geom_tippoint(aes(color=ST), size=0.8) +
  scale_color_manual(values=c("5"="#E41A1C","8"="#377EB8","239"="#4DAF4A",
                               "398"="#984EA3","105"="#FF7F00","22"="#FFFF33",
                               "30"="#A65628","45"="#F781BF","Other"="grey85")) +
  theme(legend.position="right",
        axis.text.y=element_blank(),
        axis.ticks.y=element_blank()) +
  labs(color="ST")

# ---- Clade labels — NEGATIVE offset puts them inside the tree ----
for (st in c("5","8","239","398","105","22","30","45")) {
  tips <- ann$genome[ann$ST == st]
  if (length(tips) < 5) next
  mrca <- getMRCA(tree_sub, tips)
  if (!is.null(mrca)) {
    p <- p + geom_cladelab(node=mrca, label=paste0("ST", st),
                           align=TRUE, offset=-0.08,
                           textcolor="#333333", barsize=1.5, fontsize=4,
                           angle=0, hjust=1)
  }
}

# ---- Heatmap rings — larger column labels ----
mat <- as.matrix(ann[, c("H1","H5","MecC")])
rownames(mat) <- ann$genome
p <- gheatmap(p, mat, offset=0.01, width=0.05, colnames=TRUE, color="white",
              font.size=6) +
  scale_fill_manual(values=c("FALSE"="white","TRUE"="steelblue"), name="Trait")

# ---- Country ring ----
p <- p + new_scale_fill() +
  geom_fruit(
    geom = geom_tile,
    mapping = aes(x = region, fill = region),
    offset = 0.02,
    pwidth = 0.10,
    color = "white"
  ) +
  scale_fill_manual(values=c("Europe"="#377EB8","North America"="#E41A1C",
                              "Asia"="#4DAF4A","Africa"="#984EA3",
                              "South America"="#FF7F00","Oceania"="#FFFF33",
                              "Other"="grey70"), name="Region")

# ---- Title ----
p <- p + ggtitle("S. aureus phylogeny (500 representative genomes)") +
  theme(plot.title = element_text(hjust=0.5, size=14, face="bold"))

# ---- Save ----
ggsave("manuscript/Figures/fig_phylogeny_annotated.pdf", p, width=13, height=15)
cat("wrote manuscript/Figures/fig_phylogeny_annotated.pdf\n")
