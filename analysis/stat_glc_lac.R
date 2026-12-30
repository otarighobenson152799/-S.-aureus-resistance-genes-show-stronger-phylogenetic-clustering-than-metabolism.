library(dplyr)

glc <- read.delim("results/h3_fba_growth_v3.tsv") %>% select(genome, ST, growth_glc = growth)
lac <- read.delim("results/h3_fba_lactate.tsv") %>% select(genome, ST, growth_lac = growth)
both <- inner_join(glc, lac, by = c("genome", "ST"))

# Wilcoxon — paired lactate vs glucose within each major lineage
for (s in c("5","8","239","398","105","22","30","45")) {
    sub <- both %>% filter(ST == s)
    if (nrow(sub) < 10) next
    w <- wilcox.test(sub$growth_glc, sub$growth_lac, paired = TRUE)
    cat(sprintf("ST%-5s n=%4d  glc=%.2f  lac=%.2f  p=%.3g\n",
                s, nrow(sub), mean(sub$growth_glc), mean(sub$growth_lac), w$p.value))
}
