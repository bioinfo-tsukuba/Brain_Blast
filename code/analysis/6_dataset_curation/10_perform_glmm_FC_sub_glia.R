# install.packages("glmmTMB") # ver 1.1.10
library(glmmTMB)

library(dplyr)
library(tidyverse)

library(foreach)
library(doParallel)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "6_dataset_curation"
STEP <- 10


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))



# for microglia
l <- readRDS(paste0("data/processed_data/", sub.project, "/9_DAM1_microglia_log2FC_pseudobulk_list.rds"))

d <- l$pseudo.count
m <- l$metadata

m$Age <- m$weeks_old
output <- Age_FC_Model(d, m)

write.csv(output, paste0("data/processed_data/", sub.project, "/", STEP, "_DAM1_microglia_Weeks_old_FC_Model.csv"), row.names = F)



# for astrocyte
l <- readRDS(paste0("data/processed_data/", sub.project, "/9_GFAP-low_astrocyte_log2FC_pseudobulk_list.rds"))

d <- l$pseudo.count
m <- l$metadata

m$Age <- m$weeks_old
output <- Age_FC_Model(d, m)

write.csv(output, paste0("data/processed_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_Weeks_old_FC_Model.csv"), row.names = F)



l <- readRDS(paste0("data/processed_data/", sub.project, "/9_Int1_astrocyte_log2FC_pseudobulk_list.rds"))

d <- l$pseudo.count
m <- l$metadata

m$Age <- m$weeks_old
output <- Age_FC_Model(d, m)

write.csv(output, paste0("data/processed_data/", sub.project, "/", STEP, "_Int1_astrocyte_Weeks_old_FC_Model.csv"), row.names = F)





# for oligodendrocyte
l <- readRDS(paste0("data/processed_data/", sub.project, "/9_Int1_oligodendrocyte_log2FC_pseudobulk_list.rds"))

d <- l$pseudo.count
m <- l$metadata

m$Age <- m$weeks_old
output <- Age_FC_Model(d, m)

write.csv(output, paste0("data/processed_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_Weeks_old_FC_Model.csv"), row.names = F)



