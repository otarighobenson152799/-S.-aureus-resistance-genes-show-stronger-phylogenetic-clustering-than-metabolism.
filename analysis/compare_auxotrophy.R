library(dplyr)
library(tidyr)

a <- read.delim("results/h3_auxotrophy.tsv")
a <- a[a$auxotrophic_supplements != "", ]

# Count each supplement per ST
supp <- a %>%
  separate_rows(auxotrophic_supplements, sep=";") %>%
  filter(auxotrophic_supplements != "") %>%
  count(ST, auxotrophic_supplements) %>%
  filter(n >= 5)

# Major lineages
major <- supp %>% filter(ST %in% c("5","8","239","398","105","22","30","45"))

print(major %>% arrange(desc(n)) %>% head(30))
