library(dplyr)
library(tidyr)

glc <- read.delim("results/h3_fba_growth_v3.tsv") %>%
  select(genome, ST, growth_glc = growth)
lac <- read.delim("results/h3_fba_lactate.tsv") %>%
  select(genome, ST, growth_lac = growth)

both <- inner_join(glc, lac, by = c("genome", "ST"))
cat("models with both glucose and lactate:", nrow(both), "\n")

# Ratio lactate/glucose — >1 means better on lactate
both <- both %>% mutate(ratio_lac_glc = growth_lac / growth_glc)

both %>% group_by(ST) %>%
  summarise(n=n(),
            mean_glc = mean(growth_glc),
            mean_lac = mean(growth_lac),
            mean_ratio = mean(ratio_lac_glc, na.rm=TRUE)) %>%
  filter(n >= 10) %>%
  arrange(desc(mean_ratio)) %>%
  print(n = 20)
