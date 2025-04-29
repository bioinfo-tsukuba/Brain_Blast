# define which sub project you are running !!!
# otherwise, you will import wrong codes

library(jsonlite)
library(dplyr)
library(igraph)
library(tidygraph)
library(ggplot2)
library(ggraph)
library(tidyr)


sub.project <- "1_dataset_curation"
STEP <- 3

setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


d <- read.csv(paste0("data/original_data/", sub.project, "/temp_manual/2_annotated_results_250427.csv"))

d$UBERON_ID <- gsub("UBERON:0001851", "UBERON:0000956", d$UBERON_ID) # change UBERON ID; cortex → cerebral cortex
d$UBERON_ID[d$Region == "Spinal cord"] <- "UBERON:0002240" # to change UBERON ID for UBERON:0002241, UBERON:0002242, ..., UBERON:0002263

write.csv(d, paste0("data/original_data/", sub.project, "/temp_manual/2_annotated_results_250427.csv"), row.names = F)

sub.d <- d[!duplicated(d$GSM), ]

write.csv(sub.d, paste0("data/original_data/", sub.project, "/", STEP, "_annotated_results_250427.csv"), row.names = F)


sub.d <- read.csv(paste0("data/original_data/", sub.project, "/", STEP, "_annotated_results_250427.csv"))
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

write.csv(node_edge_df, paste0("data/figure_data/", sub.project, "/", STEP, "_node_edge_target_UBERON_df.csv"))


