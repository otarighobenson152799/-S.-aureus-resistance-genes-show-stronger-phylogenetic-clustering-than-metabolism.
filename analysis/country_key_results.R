library(dplyr)

j <- read.delim("results/genome_metadata_joined.tsv")
j <- j[j$country != "" & j$country != "unknown", ]

# H1 linked genomes
h1 <- readLines("results/h1_linked_resistance.txt")
# H5 blaZ-loss genomes
h5 <- readLines("results/degraded_mrsa_true_blaZ_loss.txt")
# MecC genomes
mecc <- readLines("results/mecc_genomes_amrfinder.txt")
mecc_bare <- sapply(strsplit(mecc, "_"), function(x) paste(x[1:2], collapse="_"))

j <- j %>% mutate(
  H1 = genome %in% h1,
  H5 = genome %in% h5,
  MecC = genome %in% mecc_bare
)

cat("-- H1 co-selection by country (top 15) --\n")
j %>% filter(H1) %>% count(country, sort=TRUE) %>% head(15) %>% print()

cat("\n-- H5 blaZ-loss by country --\n")
j %>% filter(H5) %>% count(country, sort=TRUE) %>% print()

cat("\n-- MecC genomes by country --\n")
j %>% filter(MecC) %>% select(genome, ST, country, region) %>% print()
