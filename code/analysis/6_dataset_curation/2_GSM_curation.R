library(dplyr)
library(progress)
library(GEOquery)
library(Seurat)
library(httr)
library(readr)
library(stringr)
library(tidyverse)
library(progress)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "6_dataset_curation"
STEP <- 2


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/1_dataset_curation/2_function_analysis.R"))


paper_list <- read.csv("~/Projects/Brain_Blast/report/250416~250423/data/1_all_GSE.csv")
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

write.csv(GSM_description, paste0("data/original_data/", sub.project, "/", STEP, "_all_GSM.csv"), row.names = F)
write.csv(data.list, paste0("data/original_data/", sub.project, "/", STEP, "_filtered_GSM.csv"), row.names = F)

# go python

