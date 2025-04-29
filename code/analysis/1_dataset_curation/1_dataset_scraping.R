library(httr)
library(dplyr)
library(readr)
library(stringr)
library(tidyverse)
library(progress)
BiocManager::install("GEOquery")
n
library(GEOquery)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"
STEP <- 1


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


# Define terms related to papers you want to investigate
and_terms <- c("single")
or_terms <- list(c("sequencing", "transcriptome", "RNA-seq"), c("hippocampus", "cortex"))

# earliest publication date, write only year
from_year <- "2020"
to_year <- "3000"

# maximum number of collecting datasets
max_ID <- 5000

# Representative organism, make sure to add +
organism <- "Mus+musculus" # Homo+sapiens, Mus+musculus

# start web scraping
df <- collect_scRNA_seq_data_information(and_terms, or_terms, from_year, to_year, max_ID, organism)

# organism was like IC "-//IETF//DTD HTML 2.0//EN" ...
additional_df <- collect_scRNA_seq_data_information(GSE_IDs = c("GSE220477", "GSE235193"), exclude_GSE_existed = F)
df <- rbind(additional_df, df[-which(df$GSE %in% c("GSE220477", "GSE235193")), ])

# df <- lapply(list.files("~/Projects/Brain_Blast/data/original_data/1_dataset_curation/temp_GSE", full.names = T), function(x) read.csv(x))
# df_fixed <- lapply(df, function(x) {
#   x[] <- lapply(x, as.character)
#   x
# })
# df <- bind_rows(df_fixed)

# write.csv(df, paste0("data/original_data/", sub.project, "/", STEP,  "_curated_GSE.csv"), row.names = F)





