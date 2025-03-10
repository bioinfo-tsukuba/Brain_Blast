library(dplyr)
library(tidyverse)

install.packages("lme4")
library(lme4)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "2_semi_automated_celltype_annotation"
STEP <- 3


setwd("~/Projects/Brain_Blast")

metadata <- read.csv(paste0("data/metadata/1_dataset_curation/0_10X_mouse_cortex.csv"))
metadata$weeks_old <- as.numeric(metadata$weeks_old)


d <- read.csv(paste0("data/figure_data/", sub.project, "/2_celltype_RNA_count_meta_information.csv"))
colnames(d)[1] <- "Celltype"
d$sex[d$sex == "unspecified"] <- "Unknown"
d$scsn <- metadata$cell_or_nuclei[match(d$GSM, metadata$GSM)]

target.cells <- c("Astrocytes", "Microglial cells", "Oligodendrocyte precursor cells",
                  "Oligodendrocytes", "Endothelial cells", "GABAergic neurons", "Glutamatergic neurons")

d <- d %>% filter(Celltype %in% c("Microglial cells", "Astrocytes", "Oligodendrocytes")) %>%
  mutate(filter = sum(target.cells %in% Celltype) == length(target.cells)) %>%
  filter(filter) %>% group_by(GSM) %>% mutate(total = sum(nCell))



list <- proportion_binomian_glmm(d, celltype = "Microglial cells")
saveRDS(list, paste0("data/figure_data/", sub.project, "/", STEP, "_microglia_proportion_change_over_time.rds"))


list <- proportion_binomian_glmm(d, celltype = "Astrocytes")
saveRDS(list, paste0("data/figure_data/", sub.project, "/", STEP, "_astrocyte_proportion_change_over_time.rds"))


list <- proportion_binomian_glmm(d, celltype = "Oligodendrocytes")
saveRDS(list, paste0("data/figure_data/", sub.project, "/", STEP, "_oligodendrocyte_proportion_change_over_time.rds"))



