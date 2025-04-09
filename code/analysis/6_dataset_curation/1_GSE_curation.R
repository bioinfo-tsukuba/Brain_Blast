library(httr)
library(dplyr)
library(readr)
library(stringr)
library(tidyverse)
library(progress)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "6_dataset_curation"
STEP <- 1


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/1_dataset_curation/1_function_analysis.R"))



# Define terms related to papers you want to investigate
and_terms <- c("single")
or_terms <- list(c("sequencing", "transcriptome"), c("hippocampus", "striatum", "thalamus", "hypothalamus", "cerebellum"))

# earliest publication date, write only year
from_year <- "2020"
to_year <- "3000"

# maximum number of collecting datasets
max_ID <- 5000

# Representative organism, make sure to add +
organism <- "Mus+musculus" # Homo+sapiens, Mus+musculus

check_generated_term(and_terms, or_terms, organisms, from_year, to_year, max_ID)

# start web scraping
failed_ids <- c()
df <- collect_scRNA_seq_data_information(and_terms, or_terms, from_year, to_year, max_ID, organism)
l <- attach_brief_seq_method_info(df)


rdf <- recuration(failed_ids, connection.timeout = 3600)
rl <- attach_brief_seq_method_info(df)


df <- rbind(l, rl)
write.csv(df, paste0("data/original_data/", sub.project, "/", STEP, "_all_GSE.csv"), row.names = F)




