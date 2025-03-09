# after manual filtering of sample condition of each GSM saved as 0_10X_mouse_cortex.csv

library(dplyr)
library(tidyverse)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"
STEP <- 3

setwd("~/Projects/Brain_Blast")


d1 <- read.csv(paste0("data/original_data/", sub.project, "/1_curated_GSE.csv"))
d2 <- read.csv(paste0("data/original_data/", sub.project, "/2_all_curated_GSM.csv"))
d3 <- read.csv(paste0("data/original_data/", sub.project, "/2_filtered_GSM.csv"))
d4 <- read.csv(paste0("data/metadata/", sub.project, "/0_10X_mouse_cortex.csv"))


df <- data.frame(GSE = c(nrow(d1), length(unique(d2$series_id)), length(unique(d3$GSE)), length(unique(d4$GSE))),
                 GSM = c(NA, nrow(d2), nrow(d3), nrow(d4)),
                 Step = paste0("Step ", 0:3))

df <- df %>% pivot_longer(c(GSE, GSM), names_to = "Class", values_to = "Count")

write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP,  "_dataset_count_step_by_step.csv"), row.names = F)


