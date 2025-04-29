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
subd <- read.csv(paste0("data/original_data/", sub.project, "/", STEP, "_annotated_results_10X_CTX_HIP_WT_AD_250429.csv"))

d <- rbind(subd[, colnames(d)], d[!(d$GSM %in% subd$GSM), ])

write.csv(d, paste0("data/original_data/", sub.project, "/temp_manual/annotated_results_modification_history.csv"))
