library(Seurat)
library(openxlsx)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(patchwork)
library(ggforce)

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "2_semi_automated_celltype_annotation"
STEP <- 2


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250430.csv"))
metadata$Age <- as.numeric(metadata$Age)
metadata <- subset(metadata, Age >= 2)


log_file_path <- "data/processed_data/2_semi_automated_celltype_annotation/1_log/250508_064607.csv"
pseudobulk.list <- get_pseudo_bulk_list(log_file_path, metadata)


sex_df <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250508_064607/sex_summary.csv")
sex_df_wide <- sex_df %>%
  select(GSM, Chromosome, Mean_feature_count, Sex) %>%
  pivot_wider(
    names_from = Chromosome,
    values_from = Mean_feature_count,
    values_fill = 0  # NAの代わりに0を入れたい場合
  )

write.csv(sex_df_wide, paste0("data/figure_data/", sub.project, "/", STEP, "_sex_df.csv"), row.names = F)

sex_df_wide$Z <- log10(sex_df_wide$X + 0.01) - log10(sex_df_wide$Y + 0.01)
sex_df_wide_m <- subset(sex_df_wide, Sex == "Male" & Z > 2)
sex_df_wide_f <- subset(sex_df_wide, Sex == "Female" & Z < 2)
