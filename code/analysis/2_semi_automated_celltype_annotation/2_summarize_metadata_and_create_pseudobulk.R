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


# 2025 June 18

metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- as.numeric(metadata$Age)
metadata <- subset(metadata, Age >= 2)


log_file_path <- "data/processed_data/2_semi_automated_celltype_annotation/1_log/250616_142947.csv"
pseudobulk.list <- get_pseudo_bulk_list_v2(log_file_path, metadata)

# in log.csv, somehow "GSM7074196","Failed in summarizing sctype score","No error", so i manually checked and added data for pseudobulk
# check get_pseudo_bulk_list_v2 function


sex_df <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/sex_summary.csv")
sex_df_wide <- sex_df %>%
  dplyr::select(GSM, Chromosome, Mean_feature_count, Sex) %>%
  pivot_wider(
    names_from = Chromosome,
    values_from = Mean_feature_count,
    values_fill = 0  # NAの代わりに0を入れたい場合
  )

write.csv(sex_df_wide, paste0("data/figure_data/", sub.project, "/", STEP, "_sex_df.csv"), row.names = F)


for (i in c("AST", "MG", "ODC")) {
  df <- read.csv(file.path("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947", paste0("median_pseudobulk_", i, ".csv")), row.names = 1)
  df[is.na(df)] <- 1
  df <- df - 1
  
  s <- create_seurat_object(df)
  s <- Attach_metadata(s, metadata)
  
  saveRDS(s, paste0("data/figure_data/", sub.project, "/", STEP, "_seurat_object_", i, ".rds"))
}



# 2025 May 18

metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- as.numeric(metadata$Age)
metadata <- subset(metadata, Age >= 2)


log_file_path <- "data/processed_data/2_semi_automated_celltype_annotation/1_log/250519_140118.csv"
pseudobulk.list <- get_pseudo_bulk_list(log_file_path, metadata)


sex_df <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250519_140118/sex_summary.csv")
sex_df_wide <- sex_df %>%
  dplyr::select(GSM, Chromosome, Mean_feature_count, Sex) %>%
  pivot_wider(
    names_from = Chromosome,
    values_from = Mean_feature_count,
    values_fill = 0  # NAの代わりに0を入れたい場合
  )

write.csv(sex_df_wide, paste0("data/figure_data/", sub.project, "/", STEP, "_sex_df.csv"), row.names = F)


for (i in c("AST", "MG", "ODC")) {
  df <- read.csv(file.path("data/processed_data/2_semi_automated_celltype_annotation/2_250519_140118", paste0("median_pseudobulk_", i, ".csv")), row.names = 1)
  df[is.na(df)] <- 1
  df <- df - 1
  
  s <- create_seurat_object(df)
  s <- Attach_metadata(s, metadata)
  
  saveRDS(s, paste0("data/figure_data/", sub.project, "/", STEP, "_seurat_object_", i, ".rds"))
  
  ss <- s@assays$RNA@layers$scale.data
  colnames(ss) <- colnames(s)
  rownames(ss) <- rownames(s)[s@assays[["RNA"]]@meta.data[["vf_vst_counts_variable"]]]
  
  write.csv(ss, paste0("data/processed_data/", sub.project, "/", STEP, "_scaled_pb_", i, ".csv"))
}



# 2025 April 30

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


for (i in c("AST", "MG", "ODC")) {
  df <- read.csv(file.path(output_folder, paste0("median_pseudobulk_", i, ".csv")), row.names = 1)
  df[is.na(df)] <- 1
  df <- df - 1

  s <- create_seurat_object(df)
  s <- Attach_metadata(s, metadata)

  saveRDS(s, paste0("data/figure_data/", sub.project, "/", STEP, "_seurat_object_", i, ".rds"))
  
  ss <- s@assays$RNA@layers$scale.data
  colnames(ss) <- colnames(s)
  rownames(ss) <- rownames(s)[s@assays[["RNA"]]@meta.data[["vf_vst_counts_variable"]]]
  
  write.csv(ss, paste0("data/processed_data/", sub.project, "/", STEP, "_scaled_pb_", i, ".csv"))
}




