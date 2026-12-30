library(dplyr)
library(tidyr)

j <- read.delim("results/genome_metadata_joined.tsv")
j <- j[j$country != "" & j$country != "unknown", ]

# Top countries
cat("-- genomes per country --\n")
j %>% count(country, sort=TRUE) %>% head(20) %>% print()

# Country × ST (top STs)
cat("\n-- country x ST (top 15 STs) --\n")
top_st <- j %>% count(ST, sort=TRUE) %>% head(15) %>% pull(ST)
j %>% filter(ST %in% top_st) %>%
  count(country, ST) %>%
  pivot_wider(names_from=ST, values_from=n, values_fill=0) %>%
  arrange(desc(`8`)) %>%
  print(n=20)
