library(dplyr)
library(tidyverse)

install.packages("lme4")
library(lme4)


setwd("~/brain_blast/folder_for_paper/metadata")
metadata <- read.csv("3_all_criteria_true_datasets.csv")


setwd("~/brain_blast/folder_for_paper/figures/data/2_semi_automated_celltype_annotation")
d <- read.csv("2_2_celltype_RNA_count_meta_information.csv")
colnames(d)[1] <- "Celltype"
d$sex[d$sex == "unspecified"] <- "Unknown"
d$scsn <- metadata$cell_or_nuclei[match(d$GSM, metadata$GSM)]


d <- d %>% filter(Celltype %in% c("Microglial cells", "Astrocytes", "Oligodendrocytes")) %>%
  mutate(filter = sum(c("Microglial cells", "Astrocytes", "Oligodendrocytes") %in% Celltype) == 3) %>%
  filter(filter) %>% group_by(GSM) %>% mutate(total = sum(nCell))

s <- subset(d, Celltype == "Microglial cells")

set.seed(42)
m <- glmer(
  cbind(nCell, total - nCell) ~ weeks_old * model + 
    (1|GSE) + (1|sex) + (1|scsn) + (1|GSM), 
  family = binomial,
  data = s
)

list <- list(original_data = s,
             model_data = m)

saveRDS(list, "2_3_microglia_proportion_change_over_time.rds")


s <- subset(d, Celltype == "Astrocytes")

set.seed(42)
m <- glmer(
  cbind(nCell, total - nCell) ~ weeks_old * model + 
    (1|GSE) + (1|sex) + (1|scsn) + (1|GSM), 
  family = binomial,
  data = s
)

list <- list(original_data = s,
             model_data = m)

saveRDS(list, "2_3_astrocyte_proportion_change_over_time.rds")



s <- subset(d, Celltype == "Oligodendrocytes")

set.seed(42)
m <- glmer(
  cbind(nCell, total - nCell) ~ weeks_old * model + 
    (1|GSE) + (1|sex) + (1|scsn) + (1|GSM), 
  family = binomial,
  data = s
)

list <- list(original_data = s,
             model_data = m)

saveRDS(list, "2_3_oligodendrocyte_proportion_change_over_time.rds")



