library(Seurat)
library(openxlsx)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggforce)
library(tidyverse)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "6_dataset_curation"
STEP <- 15


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


l <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_all_celltype_median_count.rds")
ego <- readRDS(paste0("data/processed_data/5_glmm_sub_glia/4_GFAP-low_astrocyte_Weeks_old_FC_enrich.rds"))

target_genes <- c('Dbi', 'Nebl', 'Ppp3ca', 'Bmpr1b', 'Tox', 'Astn2', 'Lncpint', 'Exoc4', 'Sox5', 'Clasp2', 'Znrf3', 'Egfr', 'Ncoa1', 'Akap6', 'Gpld1', 'Vcl', 'Rapgef3', 'Cdh2', 'Apc', 'Rfx3', 'Tcf7l2', 'Prkn',
                  "Dab1", "Tulp3", "Rfx4", "Id4", "Sema6d", "Grcc10", "Dgat2", "Sik3", "Col11a2", "Plaat3")

list <- check_astrocyte_specific_GO_genes(l, ego, target_genes = target_genes)
stat.df <- list$statistics
write.csv(stat.df, paste0("data/figure_data/", sub.project, "/", STEP, "_median_pseudobulk_statistics_astrocyte_specific_genes_cortex.csv"), row.names = F)

stat.df <- stat.df %>% group_by(Gene) %>% mutate(filter = sum(star != "") >= 0)
stat.df <- stat.df %>% filter(filter == TRUE)

gene.levels <- unique(stat.df$Gene)

df <- subset(list$scaled_count, Gene %in% gene.levels)

write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_median_pseudobulk_of_astrocyte_specific_genes_cortex.csv"), row.names = F)



l <- readRDS(paste0("data/processed_data/", sub.project, "/7_all_celltype_median_count.rds"))
ego <- readRDS(paste0("data/processed_data/", sub.project, "/12_GFAP-low_astrocyte_Weeks_old_FC_enrich.rds"))

target_genes <- c('Dbi', 'Nebl', 'Ppp3ca', 'Bmpr1b', 'Tox', 'Astn2', 'Lncpint', 'Exoc4', 'Sox5', 'Clasp2', 'Znrf3', 'Egfr', 'Ncoa1', 'Akap6', 'Gpld1', 'Vcl', 'Rapgef3', 'Cdh2', 'Apc', 'Rfx3', 'Tcf7l2', 'Prkn',
                  "Dab1", "Tulp3", "Rfx4", "Id4", "Sema6d", "Grcc10", "Dgat2", "Sik3", "Col11a2", "Plaat3")

list <- check_astrocyte_specific_GO_genes(l, ego, target_genes = target_genes)
stat.df <- list$statistics
write.csv(stat.df, paste0("data/figure_data/", sub.project, "/", STEP, "_median_pseudobulk_statistics_astrocyte_specific_genes_hipp.csv"), row.names = F)

stat.df <- stat.df %>% group_by(Gene) %>% mutate(filter = sum(star != "") >= 0)
stat.df <- stat.df %>% filter(filter == TRUE)

gene.levels <- unique(stat.df$Gene)

df <- subset(list$scaled_count, Gene %in% gene.levels)
write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_median_pseudobulk_of_astrocyte_specific_genes_hipp.csv"), row.names = F)




ego <- readRDS(paste0("data/processed_data/", sub.project, "/12_Int1_astrocyte_Weeks_old_FC_enrich.rds"))

res <- ego@result

