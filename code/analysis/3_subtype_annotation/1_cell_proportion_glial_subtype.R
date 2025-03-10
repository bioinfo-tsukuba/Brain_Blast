library(Seurat)
library(openxlsx)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggforce)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "3_subtype_annotation"
STEP <- 1


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

target_genes <- read.csv(paste0("data/metadata/0_reference_genes.csv"))
target_genes <- unique(target_genes$x)

metadata <- read.csv(paste0("data/metadata/1_dataset_curation/0_10X_mouse_cortex.csv"))
metadata$weeks_old <- as.numeric(metadata$weeks_old)
metadata <- subset(metadata, generalized_model %in% c("WT", "AD"))
metadata <- subset(metadata, weeks_old < 60 & weeks_old > 7)



# for microglia
list <- create_pseudobulk_summary_list(metadata, glia = "Microglial cells", target_subtype = "DAM1", target_genes)

write.csv(list$Proportion_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_DAM1_microglia_RNA_count_meta_information.csv"), row.names = F)
write.csv(list$Pseudobulk_marker_median_expression_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_DAM1_microglia_pseudocount_marker_genes.csv"), row.names = F)
write.csv(list$ScType_score_df,
          paste0("data/figure_data/", sub.project, "/", STEP, "_DAM1_microglia_median_sctype_score.csv"), row.names = F)
saveRDS(list$Median_pseudobulk_list, 
        paste0("data/processed_data/", sub.project, "/", STEP, "_DAM1_microglia_median_count.rds"))



# for astrocyte
list <- create_pseudobulk_summary_list(metadata, glia = "Astrocytes", target_subtype = "GFAP-low", target_genes)

write.csv(list$Proportion_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_RNA_count_meta_information.csv"), row.names = F)
write.csv(list$Pseudobulk_marker_median_expression_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_pseudocount_marker_genes.csv"), row.names = F)
write.csv(list$ScType_score_df,
          paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_median_sctype_score.csv"), row.names = F)
saveRDS(list$Median_pseudobulk_list, 
        paste0("data/processed_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_median_count.rds"))


list <- create_pseudobulk_summary_list(metadata, glia = "Astrocytes", target_subtype = "Int.1", target_genes)

write.csv(list$Proportion_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_astrocyte_RNA_count_meta_information.csv"), row.names = F)
write.csv(list$Pseudobulk_marker_median_expression_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_astrocyte_pseudocount_marker_genes.csv"), row.names = F)
write.csv(list$ScType_score_df,
          paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_astrocyte_median_sctype_score.csv"), row.names = F)
saveRDS(list$Median_pseudobulk_list, 
        paste0("data/processed_data/", sub.project, "/", STEP, "_Int1_astrocyte_median_count.rds"))


# for oligodendrocyte

list <- create_pseudobulk_summary_list(metadata, glia = "Oligodendrocytes", target_subtype = "Int.1", target_genes)

write.csv(list$Proportion_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_RNA_count_meta_information.csv"), row.names = F)
write.csv(list$Pseudobulk_marker_median_expression_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_pseudocount_marker_genes.csv"), row.names = F)
write.csv(list$ScType_score_df,
          paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_median_sctype_score.csv"), row.names = F)
saveRDS(list$Median_pseudobulk_list, 
        paste0("data/processed_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_median_count.rds"))




