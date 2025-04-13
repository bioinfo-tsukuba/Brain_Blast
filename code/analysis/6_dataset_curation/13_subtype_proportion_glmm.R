library(dplyr)
library(tidyverse)

# install.packages("lme4")
library(lme4)

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "6_dataset_curation"
STEP <- 13


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


metadata <- read.csv(paste0("data/metadata/", sub.project, "/0_250404_hipp_AD_WT.csv"))
metadata$weeks_old <- as.numeric(metadata$weeks_old)
metadata <- subset(metadata, generalized_model %in% c("WT", "AD"))

d <- read.csv(paste0("data/figure_data/", sub.project, "/8_DAM1_microglia_RNA_count_meta_information.csv"))
output.list <- proportion_glmm(d, metadata, "DAM1")
saveRDS(output.list, paste0("data/figure_data/", sub.project, "/", STEP, "_DAM1_microglia_proportion_change_over_time.rds"))




d <- read.csv(paste0("data/figure_data/", sub.project, "/8_GFAP-low_astrocyte_RNA_count_meta_information.csv"))
output.list <- proportion_glmm(d, metadata, "GFAP-low")
saveRDS(output.list, paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_proportion_change_over_time.rds"))

output.list <- proportion_glmm(d, metadata, "Int.1")
saveRDS(output.list, paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_astrocyte_proportion_change_over_time.rds"))



d <- read.csv(paste0("data/figure_data/", sub.project, "/8_Int1_oligodendrocyte_RNA_count_meta_information.csv"))
output.list <- proportion_glmm(d, metadata, "Int.1")
saveRDS(output.list, paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_proportion_change_over_time.rds"))




