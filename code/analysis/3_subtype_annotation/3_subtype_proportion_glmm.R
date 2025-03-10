library(dplyr)
library(tidyverse)

install.packages("lme4")
library(lme4)


setwd("~/brain_blast/folder_for_paper/metadata")
metadata <- read.csv("3_all_criteria_true_datasets.csv")


setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
d <- read.csv("3_1_sub_microglia_RNA_count_meta_information.csv")
colnames(d)[1] <- "Celltype"
d$sex[d$sex == "unspecified"] <- "Unknown"
d$scsn <- metadata$cell_or_nuclei[match(d$GSM, metadata$GSM)]


ncell <- d %>% group_by(GSM) %>% summarise(n = sum(nCell))

d <- subset(d, Celltype == "DAM1")
d$total <- ncell$n[match(d$GSM, ncell$GSM)]

set.seed(42)
m <- glmer(
  cbind(nCell, total - nCell) ~ weeks_old * model + 
    (1|GSE) + (1|sex) + (1|scsn) + (1|GSM), 
  family = binomial,
  data = d
)

list <- list(original_data = d,
             model_data = m)

setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
saveRDS(list, "3_3_DAM1_proportion_change_over_time.rds")




setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
d <- read.csv("3_1_sub_astrocyte_RNA_count_meta_information.csv")

colnames(d)[1] <- "Celltype"
d$sex[d$sex == "unspecified"] <- "Unknown"
d$scsn <- metadata$cell_or_nuclei[match(d$GSM, metadata$GSM)]

ncell <- d %>% group_by(GSM) %>% summarise(n = sum(nCell))

d <- subset(d, Celltype == "GFAP-low")
d$total <- ncell$n[match(d$GSM, ncell$GSM)]

set.seed(42)
m <- glmer(
  cbind(nCell, total - nCell) ~ weeks_old * model + 
    (1|GSE) + (1|sex) + (1|scsn) + (1|GSM), 
  family = binomial,
  data = d
)

list <- list(original_data = d,
             model_data = m)

setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
saveRDS(list, "3_3_GFAP-low_proportion_change_over_time.rds")







setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
d <- read.csv("3_1_sub_astrocyte_RNA_count_meta_information.csv")

colnames(d)[1] <- "Celltype"
d$sex[d$sex == "unspecified"] <- "Unknown"
d$scsn <- metadata$cell_or_nuclei[match(d$GSM, metadata$GSM)]

ncell <- d %>% group_by(GSM) %>% summarise(n = sum(nCell))

d <- subset(d, Celltype == "Int.1")
d$total <- ncell$n[match(d$GSM, ncell$GSM)]

set.seed(42)
m <- glmer(
  cbind(nCell, total - nCell) ~ weeks_old * model + 
    (1|GSE) + (1|sex) + (1|scsn) + (1|GSM), 
  family = binomial,
  data = d
)

list <- list(original_data = d,
             model_data = m)

setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
saveRDS(list, "3_3_Int.1_astrocyte_proportion_change_over_time.rds")






setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
d <- read.csv("3_1_sub_oligodendrocyte_RNA_count_meta_information.csv")

colnames(d)[1] <- "Celltype"
d$sex[d$sex == "unspecified"] <- "Unknown"
d$scsn <- metadata$cell_or_nuclei[match(d$GSM, metadata$GSM)]

ncell <- d %>% group_by(GSM) %>% summarise(n = sum(nCell))

d <- subset(d, Celltype == "Int.1")
d$total <- ncell$n[match(d$GSM, ncell$GSM)]

set.seed(42)
m <- glmer(
  cbind(nCell, total - nCell) ~ weeks_old * model + 
    (1|GSE) + (1|sex) + (1|scsn) + (1|GSM), 
  family = binomial,
  data = d
)

list <- list(original_data = d,
             model_data = m)

setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
saveRDS(list, "3_3_Int.1_proportion_change_over_time.rds")






