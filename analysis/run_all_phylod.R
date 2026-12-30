library(caper)
library(ape)

# 1. Load and clean tree
tree <- read.tree("results/veryfasttree_core414.nwk")
bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)
tree$tip.label <- bare(tree$tip.label)
tree$node.label <- NULL
tree <- multi2di(tree)

# Patch zero-length branches
if(any(is.na(tree$edge.length) | tree$edge.length <= 0)) {
    tree$edge.length[is.na(tree$edge.length) | tree$edge.length <= 0] <- 1e-6
}

# 2. Load AMR matrix
amr <- read.delim("results/amrfinder_presence_absence_qc3699_bare.tsv",
                  row.names=1, check.names=FALSE)
common <- intersect(tree$tip.label, rownames(amr))
amr <- amr[common, , drop=FALSE]
tree <- keep.tip(tree, common)

# 3. Initialize results dataframe
results <- data.frame(
  gene = character(),
  n_pos = integer(),
  n_neg = integer(),
  D = numeric(),
  p_random = numeric(),
  p_brownian = numeric(),
  stringsAsFactors = FALSE
)

genes <- colnames(amr)
cat("Starting Fritz Purvis D analysis for", length(genes), "genes...\n")

# Helper to safely extract values
get_val <- function(x) {
  if (is.null(x) || length(x) == 0) return(NA_real_)
  return(as.numeric(x))
}

# 4. Loop over all genes
for (gene in genes) {
  cat("Processing:", gene, "... ")
  
  trait <- as.numeric(amr[, gene])
  trait[is.na(trait)] <- 0  # Ensure no NAs
  df <- data.frame(genome = rownames(amr), trait = trait, stringsAsFactors=FALSE)
  
  # Skip if no variation
  if (sum(trait) == 0 || sum(trait) == length(trait)) {
    cat("Skipped (no variation)\n")
    next
  }
  
  # Run phylo.d with robust error catching
  d_obj <- tryCatch({
    phylo.d(data = df, phy = tree, names.col = genome, binvar = trait, permut = 100)
  }, error = function(e) {
    cat("ERROR:", conditionMessage(e), "\n")
    return(NULL)
  })
  
  # Extract results safely
  if (is.null(d_obj)) {
    res <- list(D = NA_real_, p_random = NA_real_, p_brownian = NA_real_)
  } else {
    res <- list(
      D = get_val(d_obj$D),
      p_random = get_val(d_obj$Pval.rand),
      p_brownian = get_val(d_obj$Pval.brown)
    )
  }
  
  # Append to results
  results <- rbind(results, data.frame(
    gene = gene,
    n_pos = sum(trait == 1),
    n_neg = sum(trait == 0),
    D = res$D,
    p_random = res$p_random,
    p_brownian = res$p_brownian,
    stringsAsFactors = FALSE
  ))
  
  if (!is.na(res$D)) {
    cat("Done (D =", round(res$D, 3), ")\n")
  }
}

# 5. Save results
out_file <- "results/fritz_purvis_D_all_amr.tsv"
write.table(results, file = out_file, sep = "\t", row.names = FALSE, quote = FALSE)
cat("\n🏁 Done! Results saved to", out_file, "\n")
