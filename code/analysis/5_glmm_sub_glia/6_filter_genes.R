library(Seurat)
library(openxlsx)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggforce)
library(tidyverse)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "5_glmm_sub_glia"
STEP <- 6


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


l <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_all_celltype_median_count.rds")
ego <- readRDS(paste0("data/processed_data/", sub.project, "/4_GFAP-low_astrocyte_Weeks_old_FC_enrich.rds"))


stat.df <- check_astrocyte_specific_GO_genes(l, ego)

stat.df <- stat.df %>% group_by(Gene) %>% mutate(filter = sum(star != "") >= 5)
stat.df <- stat.df %>% filter(filter == TRUE)

gene.levels <- unique(stat.df$Gene)

df1 <- subset(stat.df, Gene %in% c(gene.levels))

write.csv(df1, paste0("data/figure_data/", sub.project, "/", STEP, "_median_pseudobulk_of_astrocyte_specific_genes.csv"), row.names = F)
write.csv(stat.df, paste0("data/figure_data/", sub.project, "/", STEP, "_median_pseudobulk_statistics_astrocyte_specific_genes.csv"), row.names = F)


