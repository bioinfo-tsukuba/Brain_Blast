library(lme4)
library(dplyr)
library(tidyverse)

library(foreach)
library(doParallel)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "4_glmm_all_glia"
STEP <- 2


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

# for microglia
l <- readRDS(paste0("data/processed_data/", sub.project, "/1_microglia_pseudobulk_list.rds"))

d <- l$pseudo.count
m <- l$metadata

m$Age <- m$weeks_old
output <- Age_Model_nb(d, m)

write.csv(output, paste0("data/processed_data/", sub.project, "/", STEP, "_microglia_Weeks_old_Model.csv"), row.names = F)



# for astrocyte
l <- readRDS(paste0("data/processed_data/", sub.project, "/1_astrocyte_pseudobulk_list.rds"))

d <- l$pseudo.count
m <- l$metadata

m$Age <- m$weeks_old
output <- Age_Model_nb(d, m)

write.csv(output, paste0("data/processed_data/", sub.project, "/", STEP, "_astrocyte_Weeks_old_Model.csv"), row.names = F)



# for oligodendrocyte
l <- readRDS(paste0("data/processed_data/", sub.project, "/1_oligodendrocyte_pseudobulk_list.rds"))

d <- l$pseudo.count
m <- l$metadata

m$Age <- m$weeks_old
output <- Age_Model_nb(d, m)

write.csv(output, paste0("data/processed_data/", sub.project, "/", STEP, "_oligodendrocyte_Weeks_old_Model.csv"), row.names = F)



