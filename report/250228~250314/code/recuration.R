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
setwd("~/Projects/Brain_Blast/report/250228~250314/data")
write.csv(df, paste0("1_all_GSE.csv"), row.names = F)






library(dplyr)
library(progress)
library(GEOquery)
library(Seurat)


sub.project <- "1_dataset_curation"
STEP <- 2


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

setwd("~/Projects/Brain_Blast/report/250228~250314/data")
paper_list <- read.csv("1_all_GSE.csv")
paper_list_using_mice <- paper_list %>%
  filter(Organism == "Mus musculus")
paper_list_using_mice_RNA <- paper_list_using_mice %>%
  filter(!grepl("genomic", RNA) & !grepl("other", RNA))


############################################### step 2
GSM_description <- get_GSM_data_description(paper_list_using_mice_RNA)

filtered_GSM_description_RNA <- GSM_description[grep("RNA", GSM_description$library_strategy), ]

data.list <- data.frame(filtered_GSM_description_RNA$geo_accession,
                        filtered_GSM_description_RNA$series_id,
                        filtered_GSM_description_RNA$characteristics_ch1,
                        filtered_GSM_description_RNA$title,
                        filtered_GSM_description_RNA$source_name_ch1,
                        filtered_GSM_description_RNA$growth_protocol_ch1,
                        filtered_GSM_description_RNA$treatment_protocol_ch1,
                        filtered_GSM_description_RNA$extract_protocol_ch1)
data.list[is.na(data.list)] <- ""
colnames(data.list) <- c("GSM", "GSE", "characteristics", "title",
                         "source", "growth", "treatment", "extract")

data.list <- data.list[!duplicated(data.list$GSM), ]

write.csv(GSM_description, "2_all_GSM.csv", row.names = F)
write.csv(data.list, "3_filtered_GSM.csv", row.names = F)

# go python

