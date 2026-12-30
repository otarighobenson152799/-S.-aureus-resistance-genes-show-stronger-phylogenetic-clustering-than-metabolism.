suppressMessages({library(ggtree); library(ggtreeExtra); library(ggplot2); library(ape); library(phytools); library(ggnewscale); library(dplyr)})
root <- '/home/benson/Documents/s_aureus_large_scale'
tree <- read.tree(file.path(root,'results/veryfasttree_core414.nwk')); tree$tip.label <- sub('^((GC[AF]_[0-9]+\\.[0-9]+)).*','\\1',tree$tip.label); tree$node.label <- NULL
tree <- midpoint.root(tree); tree <- di2multi(tree,tol=1e-8)
ann <- read.csv(file.path(root,'figures/source_data/figure4_tree_annotations.csv'))
p <- ggtree(tree, layout='circular', branch.length='none', size=.1)
p <- p +
  geom_fruit(data=ann, geom=geom_tile, mapping=aes(y=genome, fill=CC_group), width=.03, offset=.005, pwidth=.03, inherit.aes=FALSE) +
  ggnewscale::new_scale_fill() +
  geom_fruit(data=ann, geom=geom_tile, mapping=aes(y=genome, fill=SCCmec_group), width=.03, offset=.04, pwidth=.03, inherit.aes=FALSE) +
  ggnewscale::new_scale_fill() +
  geom_fruit(data=ann, geom=geom_tile, mapping=aes(y=genome, fill=AMR_burden), width=.03, offset=.075, pwidth=.03, inherit.aes=FALSE) +
  theme_void()
ggsave('/tmp/test_tree3.png', p, width=10, height=10, dpi=150, bg='white')
cat('done\n')
