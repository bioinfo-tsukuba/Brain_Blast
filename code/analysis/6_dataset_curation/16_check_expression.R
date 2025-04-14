# install.packages("glmmTMB")
library(glmmTMB)
# install.packages("ggeffects")
library(ggeffects)
library(dplyr)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "6_dataset_curation"
STEP <- 16


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


genes <- c("Rfx4", "Tcf7l2", "Bmpr1b", "Id4", "Rapgef3", "Vcl", "Egfr", "Znrf3", "Tox", "Sox5", "Ncoa1", "Sik3")


# cortex GFAP-low subtype
l <- readRDS(paste0("data/processed_data/5_glmm_sub_glia/1_GFAP-low_astrocyte_log2FC_pseudobulk_list.rds"))
glmm_summary <- read.csv(paste0("data/processed_data/5_glmm_sub_glia/3_GFAP-low_astrocyte_Weeks_old_FC_Model_summary.csv"))

list <- return_predicted_pseudobulk(l, glmm_summary, genes)

write.csv(list$expressoin_df, paste0("data/figure_data/", sub.project, "/", STEP, "_cortex_GFAP-low_astrocyte_target_gene_pseudobulk.csv"), 
          row.names = F)
write.csv(list$pred_df, paste0("data/figure_data/", sub.project, "/", STEP, "_cortex_GFAP-low_astrocyte_target_gene_predicted.csv"), 
          row.names = F)



# cortex GFAP-low subtype
l <- readRDS(paste0("data/processed_data/", sub.project, "/9_GFAP-low_astrocyte_log2FC_pseudobulk_list.rds"))
glmm_summary <- read.csv(paste0("data/processed_data/", sub.project, "/11_GFAP-low_astrocyte_Weeks_old_FC_Model_summary.csv"))

list <- return_predicted_pseudobulk(l, glmm_summary, genes)

write.csv(list$expressoin_df, paste0("data/figure_data/", sub.project, "/", STEP, "_hippocampus_GFAP-low_astrocyte_target_gene_pseudobulk.csv"), 
          row.names = F)
write.csv(list$pred_df, paste0("data/figure_data/", sub.project, "/", STEP, "_hippocampus_GFAP-low_astrocyte_target_gene_predicted.csv"), 
          row.names = F)




