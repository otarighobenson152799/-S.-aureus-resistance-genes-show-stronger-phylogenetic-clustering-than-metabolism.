library(caper)
library(ape)

# -----------------------------
# Parameters
# -----------------------------

# Use 100 for quick run, 1000 for final manuscript
PERMUT <- 1000

# Reproducibility seed
set.seed(42)

# -----------------------------
# Load tree
# -----------------------------

tree <- read.tree("results/veryfasttree_core414.nwk")

bare <- function(x) sub("^((GC[AF]_[0-9]+\\.[0-9]+)).*", "\\1", x)
tree$tip.label <- bare(tree$tip.label)

# Remove node labels to avoid caper label conflicts
tree$node.label <- NULL

# Resolve polytomies reproducibly
tree <- multi2di(tree)

# Patch zero-length branches
if(any(is.na(tree$edge.length) | tree$edge.length <= 0)) {
    tree$edge.length[is.na(tree$edge.length) | tree$edge.length <= 0] <- 1e-6
}

# -----------------------------
# Load AMR matrix
# -----------------------------

amr <- read.delim("results/amrfinder_presence_absence_qc3699_bare.tsv",
                  row.names=1, check.names=FALSE)

common <- intersect(tree$tip.label, rownames(amr))
amr <- amr[common, , drop=FALSE]
tree <- keep.tip(tree, common)

# -----------------------------
# Output directories
# -----------------------------

dir.create("results/phylod_objects", showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# Initialize results table
# -----------------------------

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

cat("Starting corrected Fritz Purvis D analysis for", length(genes), "genes...\n")
cat("Permutations per gene:", PERMUT, "\n\n")

# -----------------------------
# Loop over genes
# -----------------------------

for (gene in genes) {
  cat("Processing:", gene, "... ")

  trait <- as.numeric(amr[, gene])
  trait[is.na(trait)] <- 0

  # Skip genes with no variation
  if (sum(trait) == 0 || sum(trait) == length(trait)) {
    cat("Skipped: no variation\n")
    next
  }

  df <- data.frame(
    genome = rownames(amr),
    trait = trait,
    stringsAsFactors = FALSE
  )

  # Safe filename
  safe_gene <- gsub("[^A-Za-z0-9._-]", "_", gene)
  rds_file <- file.path("results/phylod_objects", paste0(safe_gene, ".rds"))

  d_obj <- NULL

  if (file.exists(rds_file)) {
    d_obj <- readRDS(rds_file)
  } else {
    d_obj <- tryCatch({
      set.seed(42)
      phylo.d(
        data = df,
        phy = tree,
        names.col = genome,
        binvar = trait,
        permut = PERMUT
      )
    }, error = function(e) {
      cat("ERROR:", conditionMessage(e), "\n")
      NULL
    })

    if (!is.null(d_obj)) {
      saveRDS(d_obj, rds_file)
    }
  }

  if (is.null(d_obj)) {
    D_val <- NA_real_
    p_random <- NA_real_
    p_brownian <- NA_real_
  } else {
    txt <- capture.output(print(d_obj))

    d_line     <- grep("Estimated D", txt, value = TRUE)
    rand_line  <- grep("random", txt, ignore.case = TRUE, value = TRUE)
    brown_line <- grep("Brownian", txt, ignore.case = TRUE, value = TRUE)

    D_val <- NA_real_
    p_random <- NA_real_
    p_brownian <- NA_real_

    if (length(d_line) > 0) {
      D_val <- suppressWarnings(
        as.numeric(sub(".*:[[:space:]]*", "", d_line[1]))
      )
    }

    if (length(rand_line) > 0) {
      p_random <- suppressWarnings(
        as.numeric(sub(".*:[[:space:]]*", "", rand_line[1]))
      )
    }

    if (length(brown_line) > 0) {
      p_brownian <- suppressWarnings(
        as.numeric(sub(".*:[[:space:]]*", "", brown_line[1]))
      )
    }
  }

  results <- rbind(results, data.frame(
    gene = gene,
    n_pos = sum(trait == 1),
    n_neg = sum(trait == 0),
    D = D_val,
    p_random = p_random,
    p_brownian = p_brownian,
    stringsAsFactors = FALSE
  ))

  cat(
    "Done: D =", ifelse(is.na(D_val), "NA", round(D_val, 3)),
    "| p_random =", ifelse(is.na(p_random), "NA", p_random),
    "| p_brownian =", ifelse(is.na(p_brownian), "NA", p_brownian),
    "\n"
  )
}

# -----------------------------
# Save final table
# -----------------------------

out_file <- "results/fritz_purvis_D_all_amr_v2.tsv"

write.table(
  results,
  file = out_file,
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("\nDone! Results saved to", out_file, "\n")
