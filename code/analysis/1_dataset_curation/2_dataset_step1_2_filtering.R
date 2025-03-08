library(dplyr)
library(progress)
BiocManager::install("GEOquery")
n
library(GEOquery)
library(Seurat)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"
STEP <- 2


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))



############################################### step 1
paper_list <- read.csv(paste0("data/original_data/", sub.project, "/1_curated_GSE.csv"))
paper_list_using_mice <- paper_list %>%
  filter(Organism == "Mus musculus")
paper_list_using_mice_RNA <- paper_list_using_mice %>%
  filter(!grepl("genomic", RNA) & !grepl("other", RNA))


############################################### step 2

GSM_description <- get_GSM_data_description(paper_list_using_mice_RNA)
filtered_GSM_description <- filter_RNA_and_region(GSM_description, region = "Cortex")

write.csv(GSM_description, paste0("data/original_data/", sub.project, "/", STEP,  "_all_curated_GSM.csv"), row.names = F)
write.csv(filtered_GSM_description, paste0("data/original_data/", sub.project, "/", STEP,  "_filtered_GSM.csv"), row.names = F)





