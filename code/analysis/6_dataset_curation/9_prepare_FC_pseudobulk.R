library(Seurat)
library(openxlsx)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggforce)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "6_dataset_curation"
STEP <- 9


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

target_genes <- read.csv(paste0("data/metadata/0_reference_genes.csv"))
genes <- unique(target_genes$x)


metadata <- read.csv(paste0("data/metadata/", sub.project, "/0_250404_hipp_AD_WT.csv"))
metadata$weeks_old <- as.numeric(metadata$weeks_old)
metadata <- subset(metadata, generalized_model %in% c("WT", "AD"))


# for microglia
d <- readRDS(paste0("data/processed_data/", sub.project, "/8_DAM1_microglia_median_count.rds"))

pm <- pseudo.bulk.list(d, "DAM1", genes, metadata)

saveRDS(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_DAM1_microglia_log2FC_pseudobulk_list.rds"))



# for astrocyte
d <- readRDS(paste0("data/processed_data/", sub.project, "/8_GFAP-low_astrocyte_median_count.rds"))

pm <- pseudo.bulk.list(d, "GFAP-low", genes, metadata)

saveRDS(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_log2FC_pseudobulk_list.rds"))


d <- readRDS(paste0("data/processed_data/", sub.project, "/8_Int1_astrocyte_median_count.rds"))

pm <- pseudo.bulk.list(d, "Int.1", genes, metadata)

saveRDS(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_Int1_astrocyte_log2FC_pseudobulk_list.rds"))



# for oligodendrocyte
d <- readRDS(paste0("data/processed_data/", sub.project, "/8_Int1_oligodendrocyte_median_count.rds"))

pm <- pseudo.bulk.list(d, "Int.1", genes, metadata)

saveRDS(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_log2FC_pseudobulk_list.rds"))


