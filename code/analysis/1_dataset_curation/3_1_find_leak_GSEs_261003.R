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


# many leak found

d0 <- read.csv("data/original_data/1_dataset_curation/curated_GSE_GSM/1_checked_GSE_GSM.csv")
d0_all_gses <- unique(d0$GSE)
d0_all_gsms <- unique(unlist(strsplit(d0$GSM, ";")))

d1_mouse_gsms <- unique(unlist(strsplit(d0$GSM[d0$Organism == "Mus musculus"], ";")))
d1_mouse_gses <- unique(d0$GSE[d0$Organism == "Mus musculus"])

colns <- c("GSE", "GSM", "GSE_link", "Study_link", "Study_title", "Region", "UBERON_ID", 
           "Sex", "Age", "scsn" , "Platform", "Strain", "Genotype", "Allele",
           "Generalized_genotype", "Condition", "Treatment", "Model", "Note")
d1 <- rbind(
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/1_annotated_results_250430.csv")[,colns],
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/2_annotated_results_scREAD_250518.csv")[,colns],
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/3_annotated_results_260930.csv")[,colns]
)
d1 <- d1[!duplicated(d1$GSM), ]
d1 <- subset(d1, GSM %in% d1_mouse_gsms)


d4 <- read.csv(paste0("data/processed_data/", sub.project, "/", STEP, "_2_10X_CH_WA_mouse_261003.csv"))

positive_GSE <- unique(d4$GSE)
positive_GSM <- d4$GSM
negative_GSM <- setdiff(d1$GSM, positive_GSM)
negative_GSE <- d1$GSE[d1$GSM %in% negative_GSM]
set.seed(42)
negative_GSE <- sample(negative_GSE, length(positive_GSM))

set.seed(42)
available_GSM <- setdiff(d1$GSM, positive_GSM)
negative_GSM <- character(length(negative_GSE))
for (i in seq_along(negative_GSE)) {
  candidates <- setdiff(d1$GSM[d1$GSE == negative_GSE[i]], c(positive_GSM, negative_GSM))
  
  if (length(candidates) > 0) {
    negative_GSM[i] <- sample(candidates, 1)
  } else {
    remaining <- setdiff(available_GSM, negative_GSM)
    negative_GSM[i] <- sample(remaining, 1)
  }
}

target_gse <- unique(c(positive_GSE, negative_GSE))
target_gse <- gsub("GSE0", "GSE", target_gse)

df <- lapply(paste0("data/original_data/1_dataset_curation/curated_GSE/", target_gse, ".csv"), read.csv)
df <- do.call(rbind, df)
df$GSE <- gsub("GSE0", "GSE", df$GSE)
df <- df[!duplicated(df$GSM), ]
df_test <- subset(df, GSM %in% c(positive_GSM, negative_GSM))

df_test$Label <- ifelse(df_test$GSM %in% positive_GSM, 1, 0)
write.csv(df_test, "data/processed_data/1_dataset_curation/3_3_train_261003.csv")

cln <- colnames(df)
leak_GSE <- setdiff(d1_mouse_gses, d1$GSE)
leak_GSE_df <- lapply(paste0("data/original_data/1_dataset_curation/curated_GSE/", leak_GSE, ".csv"), read.csv)
leak_GSE_df <- lapply(leak_GSE_df, function(df) mutate(df, across(everything(), as.character)))
leak_GSE_df <- bind_rows(leak_GSE_df)
leak_GSE_df <- leak_GSE_df[!duplicated(leak_GSE_df$GSM), ]

colns <- c("GSE", "GSM", "GSE_link", "Study_link", "Study_title", "Region", "UBERON_ID", 
           "Sex", "Age", "scsn" , "Platform", "Strain", "Genotype", "Allele",
           "Generalized_genotype", "Condition", "Treatment", "Model", "Note")
d1 <- rbind(
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/1_annotated_results_250430.csv")[,colns],
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/2_annotated_results_scREAD_250518.csv")[,colns],
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/3_annotated_results_260930.csv")[,colns]
)

leak_GSE_df <- subset(leak_GSE_df, !(GSM %in% d1$GSM))
write.csv(leak_GSE_df, "data/processed_data/1_dataset_curation/3_3_test_261003.csv")


d1 <- d1[!duplicated(d1$GSM), ]
d1 <- subset(d1, GSM %in% d1_mouse_gsms)

length(d1_mouse_gsms) # 173001
nrow(d1) # 94060
nrow(leak_GSE_df) # 78941
setdiff(d1_mouse_gsms, c(d1$GSM, leak_GSE_df$GSM)) # character(0)


# after annotation

# iharuto@lotka:/data01/iharuto/cell-io-BrainBlast$ conda run -n gemma-vllm python script/07_format_pass_gemma.py
# predictions: 78941 (0 parse errors) | passing GSE: 117 | GSM rows: 15659 ({'gemma_label=1': 13254, 'gemma_label=0': 2405}) -> /data01/iharuto/cell-io-BrainBlast/outputs/unlabeled_prediction/pass_gemma.csv
# progress | GSE: 424 / 424 (100.0%) | GSM: 78941 / 78941 (100.0%)

colns <- c("GSE", "GSM", "GSE_link", "Study_link", "Study_title", "Region", "UBERON_ID", 
           "Sex", "Age", "scsn" , "Platform", "Strain", "Genotype", "Allele",
           "Generalized_genotype", "Condition", "Treatment", "Model", "Note")

d_missed <- read.csv("data/original_data/1_dataset_curation/manually_annotated_data/4_261005_missed_GSEs.csv")[,colns]
corrected_leak_GSE_df <- readr::read_csv("data/processed_data/1_dataset_curation/3_3_test_261003.csv", col_select = 1:3)
d0 <- read.csv("data/original_data/1_dataset_curation/curated_GSE_GSM/1_checked_GSE_GSM.csv")
d0_all_gses <- unique(d0$GSE)
d0_all_gsms <- unique(unlist(strsplit(d0$GSM, ";")))
d1_mouse_gsms <- unique(unlist(strsplit(d0$GSM[d0$Organism == "Mus musculus"], ";")))
d1_mouse_gses <- unique(d0$GSE[d0$Organism == "Mus musculus"])

artificial_gsm_1 <- d_missed$GSM[grepl("COHORT_1", d_missed$Note)]
artificial_gsm_2 <- d_missed$GSM[grepl("COHORT_2", d_missed$Note)]
artificial_gsm_3 <- d_missed %>% filter(GSE == "GSE95315") %>% filter(as.numeric(Age) < 2 | as.numeric(Age) > 4)
artificial_gsm_3 <- artificial_gsm_3$GSM
artificial_gsm_4 <- d_missed %>% filter(GSE == "GSE95315") %>% filter(as.numeric(Age) > 2 & as.numeric(Age) < 4)
artificial_gsm_4 <- artificial_gsm_4$GSM
artificial_gsm_5 <- d_missed %>% filter(GSE == "GSE99888") %>% filter(as.numeric(Age) < 5)
artificial_gsm_5 <- artificial_gsm_5$GSM
artificial_gsm_6 <- d_missed %>% filter(GSE == "GSE99888") %>% filter(as.numeric(Age) > 5)
artificial_gsm_6 <- artificial_gsm_6$GSM
unique(d_missed$Age[d_missed$GSE == "GSE104323"])
# [1] "-0.6428571429" "0"             "17.14285714"   "18.85714286"   "2.571428571"   "2.714285714"  
# [7] "3.285714286"   "0.7142857143" 
artificial_gsm_7 <- d_missed %>% filter(GSE == "GSE104323") %>% group_by(GSM) %>% mutate(group = which(Age == unique(d_missed$Age[d_missed$GSE == "GSE104323"])))

length(d0_all_gses) # 2249
length(unique(d0_all_gsms)) # 184385

d0_all_gsms[d0_all_gsms %in% artificial_gsm_1] <- "GSM000001"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_2] <- "GSM000002"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_3] <- "GSM000003"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_4] <- "GSM000004"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_5] <- "GSM000005"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_6] <- "GSM000006"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 1]] <- "GSM000007"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 2]] <- "GSM000008"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 3]] <- "GSM000009"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 4]] <- "GSM000010"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 5]] <- "GSM000011"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 6]] <- "GSM000012"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 7]] <- "GSM000013"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 8]] <- "GSM000014"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_1] <- "GSM000001"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_2] <- "GSM000002"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_3] <- "GSM000003"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_4] <- "GSM000004"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_5] <- "GSM000005"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_6] <- "GSM000006"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 1]] <- "GSM000007"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 2]] <- "GSM000008"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 3]] <- "GSM000009"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 4]] <- "GSM000010"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 5]] <- "GSM000011"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 6]] <- "GSM000012"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 7]] <- "GSM000013"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 8]] <- "GSM000014"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_1] <- "GSM000001"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_2] <- "GSM000002"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_3] <- "GSM000003"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_4] <- "GSM000004"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_5] <- "GSM000005"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_6] <- "GSM000006"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 1]] <- "GSM000007"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 2]] <- "GSM000008"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 3]] <- "GSM000009"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 4]] <- "GSM000010"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 5]] <- "GSM000011"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 6]] <- "GSM000012"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 7]] <- "GSM000013"
d_missed$GSM[d_missed$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 8]] <- "GSM000014"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_1] <- "GSM000001"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_2] <- "GSM000002"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_3] <- "GSM000003"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_4] <- "GSM000004"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_5] <- "GSM000005"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_6] <- "GSM000006"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 1]] <- "GSM000007"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 2]] <- "GSM000008"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 3]] <- "GSM000009"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 4]] <- "GSM000010"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 5]] <- "GSM000011"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 6]] <- "GSM000012"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 7]] <- "GSM000013"
corrected_leak_GSE_df$GSM[corrected_leak_GSE_df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 8]] <- "GSM000014"

length(d0_all_gses) # 2249
length(unique(d0_all_gsms)) # 171609
length(d1_mouse_gses) # 2103
length(unique(d1_mouse_gsms)) # 160225

corrected_leak_GSE_df <- subset(corrected_leak_GSE_df, GSM %in% d1_mouse_gsms)
length(unique(corrected_leak_GSE_df$GSE)) # 424
length(unique(corrected_leak_GSE_df$GSM)) # 66165
nrow(d_missed) # 15659
sum(grepl("gemma_label=1",d_missed$Note)) # 13254
sum(grepl("gemma_label=0",d_missed$Note)) # 2405

unique(d_missed$GSE[grepl("gemma_label=1",d_missed$Note)]) |> length() # 117
unique(d_missed$GSM[grepl("gemma_label=1",d_missed$Note)]) |> length() # 478

d_missed_10X <- subset(d_missed, Platform == "10X" & grepl("gemma_label=1", Note))
unique(d_missed_10X$GSE) |> length() # 113
unique(d_missed_10X$GSM) |> length() # 437

uberons <- unlist(lapply(strsplit(d_missed_10X$UBERON_ID, ";"), unlist))
ont <- readRDS(paste0("data/processed_data/", sub.project,"/3_nervous-minimal_250428.rds"))

relationship <- read.csv(paste0("data/original_data/", sub.project, "/0_UBERON_pred_relationship_checked.csv"))
relationship <- subset(relationship, !is.na(Manual_check))
node_edge_df <- get_graph(ont, uberons, root_node = "UBERON:0000956")

node_edge_df$Mesoregion <- "Hippocampus"
node_edge_df$Mesoregion[grepl("area", node_edge_df$Label) | grepl("cortex", node_edge_df$Label)] <- "Cortex"
node_edge_df$Mesoregion[node_edge_df$Label == "retrosplenial region"] <- "Cortex"
node_edge_df <- node_edge_df[order(node_edge_df$Mesoregion), ]

d_missed_CH <- d_missed_10X[grepl("UBERON", d_missed_10X$UBERON_ID),]
n <- which(colnames(d_missed_10X) == "UBERON_ID")
mr <- apply(d_missed_CH, 1, function(x) {
  ub <- unlist(strsplit(x[[n]], ";"))
  paste(unique(node_edge_df$Mesoregion[node_edge_df$ID %in% ub]), collapse = ";")
})
d_missed_CH$Mesoregion <- mr
d_missed_CH <- d_missed_CH[apply(d_missed_CH, 1, function(x) {
  ub <- unlist(strsplit(x[[n]], ";"))
  all(ub %in% node_edge_df$ID)
}),]

d_missed_CH_gsms <- unique(d_missed_CH$GSM)
length(d_missed_CH_gsms) # 412
d_missed_CH_gses <- unique(d_missed_CH$GSE)
length(d_missed_CH_gses) # 105

d_missed_WA <- subset(d_missed_CH, Model %in% c("WT", "AD"))
d_missed_WA_gsms <- unique(d_missed_WA$GSM)
length(d_missed_WA_gsms) # 284
d_missed_WA_gses <- unique(d_missed_WA$GSE)
length(d_missed_WA_gses) # 89

