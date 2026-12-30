suppressMessages({library(ggtree); library(ggtreeExtra); library(ggplot2); library(ape); library(phytools); library(dplyr)})
tree <- read.tree('results/veryfasttree_core414.nwk')
tree$tip.label <- sub('^((GC[AF]_[0-9]+\\.[0-9]+)).*','\\1',tree$tip.label)
tree$node.label <- NULL
tree <- midpoint.root(tree); tree <- di2multi(tree, tol=1e-8)
ann <- read.csv('figures/source_data/figure4_tree_annotations.csv', check.names=FALSE)
p <- ggtree(tree, layout='circular', branch.length='none', size=0.1) %<+% ann +
  geom_tippoint(aes(color=group), size=0.15) +
  geom_fruit(data=ann, geom=geom_tile, mapping=aes(y=label, fill=CC_group), width=0.08, offset=0.02, pwidth=0.1) +
  theme_void()
ggsave('/tmp/test_tree.png', p, width=10, height=10, dpi=150, bg='white')
cat('done\n')
