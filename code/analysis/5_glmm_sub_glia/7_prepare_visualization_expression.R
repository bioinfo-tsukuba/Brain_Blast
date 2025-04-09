install.packages("glmmTMB")
library(glmmTMB)
install.packages("ggeffects")
library(ggeffects)
library(dplyr)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "5_glmm_sub_glia"
STEP <- 7


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


genes <- read.csv(paste0("data/figure_data/", sub.project, "/6_median_pseudobulk_statistics_astrocyte_specific_genes.csv"))
genes <- unique(genes$Gene)

genes <- genes[-3] # remove Prkd1 as it is not associated with Wnt signaling or tissue development


# GFAP-low subtype
l <- readRDS(paste0("data/processed_data/", sub.project, "/1_GFAP-low_astrocyte_log2FC_pseudobulk_list.rds"))
glmm_summary <- read.csv(paste0("data/processed_data/", sub.project, "/3_GFAP-low_astrocyte_Weeks_old_FC_Model_summary.csv"))

list <- return_predicted_pseudobulk(l, glmm_summary, genes)

write.csv(list$expressoin_df, paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_target_gene_pseudobulk.csv"), 
          row.names = F)
write.csv(list$pred_df, paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_target_gene_predicted.csv"), 
          row.names = F)



# Int.1 subtype
l <- readRDS(paste0("data/processed_data/", sub.project, "/1_Int1_astrocyte_log2FC_pseudobulk_list.rds"))
glmm_summary <- read.csv(paste0("data/processed_data/", sub.project, "/3_Int1_astrocyte_Weeks_old_FC_Model_summary.csv"))

list <- return_predicted_pseudobulk(l, glmm_summary, genes)

write.csv(list$expressoin_df, paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_astrocyte_target_gene_pseudobulk.csv"), 
          row.names = F)
write.csv(list$pred_df, paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_astrocyte_target_gene_predicted.csv"), 
          row.names = F)



