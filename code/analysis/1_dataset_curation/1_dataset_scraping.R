library(httr)
library(dplyr)
library(readr)
library(stringr)
library(tidyverse)
library(progress)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"
STEP <- 1


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))



setwd("~/brain_blast/folder_for_paper/metadata")
folder <- "10x_mouse_cortex"

# Define terms related to papers you want to investigate
and_terms <- c("cortex", "single")
or_terms <- list(c("sequencing", "transcriptome"))

# earliest publication date, write only year
from_year <- "2020"
to_year <- "3000"

# maximum number of collecting datasets
max_ID <- 5000

# Representative organism, make sure to add +
organism <- "Mus+musculus" # Homo+sapiens, Mus+musculus

# start web scraping
df <- collect_scRNA_seq_data_information(and_terms, or_terms, from_year, to_year, max_ID, organism)

# evaluate if each dataset is about sc/snRNA-seq and its preparation protocol
new_df <- df
results <- pmap(
  list(new_df$Summary, new_df$Design, new_df$Preparation),
  detect_sequencing_protocol_v2
)

results <- do.call(rbind.data.frame, results)
colnames(results) <- c("seq", "type")

l <- cbind.data.frame(df, results)

write.csv(l, paste0("data/original_data/", sub.project, "/", STEP,  "_curated_GSE.csv"), row.names = F)




