library(dplyr)

g <- read.delim("results/h3_fba_growth_v3.tsv")
g <- g[g$status == "optimal" & g$growth > 0, ]

# Pairwise Wilcoxon across all STs with BH correction
pw <- pairwise.wilcox.test(g$growth, g$ST, p.adjust.method = "BH")

# Convert to a tidy table
pw_df <- as.data.frame(pw$p.value)
pw_df$ST1 <- rownames(pw_df)
pw_long <- tidyr::pivot_longer(pw_df, -ST1, names_to = "ST2", values_to = "p_adj")
pw_long <- pw_long[!is.na(pw_long$p_adj), ]
pw_long <- pw_long[order(pw_long$p_adj), ]

write.table(pw_long, "results/h3_pairwise_wilcoxon.tsv",
            sep="\t", row.names=FALSE, quote=FALSE)

cat("Total pairwise comparisons:", nrow(pw_long), "\n")
cat("Significant (p_adj < 0.05):", sum(pw_long$p_adj < 0.05), "\n")
cat("\nTop 20 most significant pairs:\n")
print(head(pw_long, 20))
