# define which sub project you are running !!!
# otherwise, you will import wrong codes

library(jsonlite)
library(dplyr)
library(igraph)
library(tidygraph)
library(ggplot2)
library(ggraph)
library(tidyr)
library(rvest)


sub.project <- "1_dataset_curation"
STEP <- 3

setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

d_all <- read.csv(paste0("data/original_data/", sub.project, "/temp_manual/1_annotated_results_250430.csv"))

d <- read.csv(paste0("data/original_data/", sub.project, "/temp_manual/2_annotated_CTX_HIP_scREAD_added_250518.csv"))
d <- rbind(d, subset(d_all, !(d_all$GSM %in% d$GSM)))
sub.d <- d[!duplicated(d$GSM), ]

write.csv(sub.d, paste0("data/original_data/", sub.project, "/", STEP, "_annotated_results_250518.csv"), row.names = F)

sub.d <- read.csv(paste0("data/original_data/", sub.project, "/", STEP, "_annotated_results_250518.csv"))
sub.d.target <- subset(sub.d, Platform == "10X" & Model %in% c("WT", "AD") & grepl("UBERON", UBERON_ID))
uberons <- unlist(lapply(strsplit(sub.d.target$UBERON_ID, ";"), unlist))


# ont_full <- fromJSON(paste0("data/original_data/", sub.project,"/0_uberon-full_250428.json")) # download from http://obophenotype.github.io/uberon/current_release/
# ont_nervous <- fromJSON(paste0("data/original_data/", sub.project,"/0_nervous-minimal_250428.json")) # download from http://obophenotype.github.io/uberon/current_release/
# 
# nervous_uberon <- ont_nervous[["graphs"]][["nodes"]][[1]][["id"]][grepl("UBERON", ont_nervous[["graphs"]][["nodes"]][[1]][["id"]])]
# 
# ont_full_edge <- ont_full[["graphs"]][["edges"]][[1]]
# ont_full_edge$pred[ont_full_edge$pred != "is_a"] <- ont_full[["graphs"]][["nodes"]][[1]][["lbl"]][match(
#   ont_full_edge$pred[ont_full_edge$pred != "is_a"], ont_full[["graphs"]][["nodes"]][[1]][["id"]]
# )]
# ont_full[["graphs"]][["edges"]][[1]] <- subset(ont_full_edge, sub %in% nervous_uberon & obj %in% nervous_uberon)
# ont_full[["graphs"]][["nodes"]][[1]] <- subset(ont_full[["graphs"]][["nodes"]][[1]], id %in% nervous_uberon)
# 
# saveRDS(ont_full, paste0("data/original_data/", sub.project,"/", STEP, "_nervous-minimal_250428.rds"))


ont <- readRDS(paste0("data/original_data/", sub.project,"/", STEP, "_nervous-minimal_250428.rds"))

# edge <- ont[["graphs"]][["edges"]][[1]][, 1:3]
# edge <- edge[!duplicated(edge$pred), ]
# write.csv(edge, paste0("data/original_data/", sub.project, "/", STEP, "_pred_relationship.csv"))

relationship <- read.csv(paste0("data/original_data/", sub.project, "/", STEP, "_UBERON_pred_relationship_checked.csv"))
relationship <- subset(relationship, !is.na(Manual_check))

node_edge_df <- get_graph(ont, uberons, root_node = "UBERON:0000956")

node_edge_df$Mesoregion <- "Hippocampus"
node_edge_df$Mesoregion[grepl("area", node_edge_df$Label) | grepl("cortex", node_edge_df$Label)] <- "Cortex"
node_edge_df$Mesoregion[node_edge_df$Label == "retrosplenial region"] <- "Cortex"

write.csv(node_edge_df, paste0("data/figure_data/", sub.project, "/", STEP, "_node_edge_target_UBERON_df_250518.csv"), row.names = F)

node_edge_df <- read.csv(paste0("data/figure_data/", sub.project, "/", STEP, "_node_edge_target_UBERON_df_250518.csv"))



# 
# curated_GSE <- read.csv(paste0("data/original_data/", sub.project, "/curated_GSE_GSM/1_checked_GSE_GSM.csv"))
# curated_GSE <- curated_GSE %>% separate_rows(GSM, sep = ";")
# curated_GSE_mouse <- subset(curated_GSE, Organism == "Mus musculus")
# curated_GSE_mouse <- curated_GSE_mouse[!duplicated(curated_GSE_mouse$GSM), ]


sub.d <- read.csv(paste0("data/original_data/", sub.project, "/3_annotated_results_250518.csv"))
curated_GSE_10X <- subset(sub.d, Platform == "10X")
curated_GSE_WTAD <- subset(curated_GSE_10X, Model %in% c("WT", "AD"))
curated_GSE_CTXHIP <- sub.d.target[unlist(lapply(strsplit(sub.d.target$UBERON_ID, ";"), function(x) {
   all(unlist(x) %in% node_edge_df$ID)
})), ]

# df <- data.frame(GSE = c(length(unique(curated_GSE$GSE)), length(unique(sub.d$GSE)), length(unique(curated_GSE_10X$GSE)), length(unique(curated_GSE_WTAD$GSE)), length(unique(curated_GSE_CTXHIP$GSE))),
#                  GSM = c(length(unique(curated_GSE$GSM)), length(unique(curated_GSE_mouse$GSM)), length(unique(curated_GSE_10X$GSM)), length(unique(curated_GSE_WTAD$GSM)), length(unique(curated_GSE_CTXHIP$GSM))),
#                  Note = c("Curated", "Mouse", "10X", "WT/AD", "CTX/HIP"))
df <- data.frame(GSE = c(730, length(unique(sub.d$GSE)), length(unique(curated_GSE_10X$GSE)), length(unique(curated_GSE_WTAD$GSE)), length(unique(curated_GSE_CTXHIP$GSE))),
                 GSM = c(65590, nrow(sub.d), length(unique(curated_GSE_10X$GSM)), length(unique(curated_GSE_WTAD$GSM)), length(unique(curated_GSE_CTXHIP$GSM))),
                 Note = c("Curated", "Mouse", "10X", "WT/AD", "CTX/HIP"))
write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_filter_process_250518.csv"), row.names = F)


curated_GSE_CTXHIP$Mesoregion <- unlist(lapply(strsplit(curated_GSE_CTXHIP$UBERON_ID, ";"), function(x) {
  paste(unique(node_edge_df$Mesoregion[node_edge_df$ID %in% unlist(x)]), collapse = ";")
}))
write.csv(curated_GSE_CTXHIP, paste0("data/original_data/", sub.project, "/", STEP, "_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"), row.names = F)

Mesoregion_df <- curated_GSE_CTXHIP %>% group_by(Model, Mesoregion) %>% summarise(Count = length(GSE))
write.csv(Mesoregion_df, paste0("data/figure_data/", sub.project, "/", STEP, "_mesoregion_WTAD_250518.csv"), row.names = F)

sankey_df <- curated_GSE_CTXHIP[, c("GSM", "Model", "Mesoregion", "scsn", "Sex", "Age")]
write.csv(sankey_df, paste0("data/figure_data/", sub.project, "/", STEP, "_metadata_sanky_250518.csv"), row.names = F)


df <- curated_GSE_10X[, c("GSM", "Model", "Genotype", "Treatment")]
df$Remained <- df$GSM %in% curated_GSE_CTXHIP$GSM

sort(unique(df$Model))
df[df$Model == "alcohol", "Model"] <- "Alcohol"
df[df$Model == "alcohol;AD", "Model"] <- "Alcohol;AD"
df[df$Model == "Alzheimer's disease", "Model"] <- "AD"
df[df$Model == "Alzheimer's disease'", "Model"] <- "AD"
df[df$Model == "WT'", "Model"] <- "WT"
df[df$Model == "Microglia_deletion", "Model"] <- "MG_depletion"
df[df$Model == "Obesity'", "Model"] <- "Obesity"
df[df$Model == "High calory'", "Model"] <- "High calory"
df[df$Model == "Foxp1cKO", "Model"] <- "Unknown"
df[df$Model == "Fear_conditioning", "Model"] <- "Fear conditioning"

write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_model_genotype_treatment_250518.csv"), row.names = F)

