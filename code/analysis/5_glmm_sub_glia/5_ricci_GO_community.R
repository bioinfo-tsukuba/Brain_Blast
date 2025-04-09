library(patchwork)
library(ggplot2)
library(igraph)
library(clusterProfiler)
library(dplyr)
library(doParallel)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "5_glmm_sub_glia"
STEP <- 5

setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


ego <- readRDS(paste0("data/processed_data/", sub.project, "/4_GFAP-low_astrocyte_Weeks_old_FC_enrich.rds"))
result <- GO_genes_jaccard_to_ricci_network(ego)
saveRDS(result, paste0("data/processed_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_FC_model_GO_ricci_flow_community_list.rds"))


list <- create_edge_node_list(result)

write.csv(list$node_df, paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_FC_GO_node.csv"), row.names = F)
write.csv(list$edge_df, paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_FC_GO_edge.csv"), row.names = F)


