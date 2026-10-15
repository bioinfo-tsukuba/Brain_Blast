library(httr)
library(dplyr)
library(stringr)
library(readr)
library(stringr)
library(tidyverse)
library(progress)
BiocManager::install("GEOquery")
n
library(GEOquery)
library(rvest)
library(xml2)
library(htmltools)  # unescapeのために使用


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"
STEP <- 1


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


# done in 2026 / Sept / 30

# Define terms related to papers you want to investigate
and_terms <- c("single")
or_terms <- list(c("sequencing", "transcriptome", "RNA-seq"), c("hippocampus", "cortex"))

# earliest publication date, write only year
from_year <- "2025"
to_year <- "3000"

# maximum number of collecting datasets
max_ID <- 10000

# Representative organism, make sure to add +
organism <- "Mus+musculus" # Homo+sapiens, Mus+musculus

# start web scraping
df <- collect_scRNA_seq_data_information_v2(and_terms, or_terms, from_year, to_year, max_ID, organism, include_GSM_in_query = T)



colns <- c("GSE", "GSM", "Organism")

df <- lapply(list.files("~/Projects/Brain_Blast/data/original_data/1_dataset_curation/curated_GSE", full.names = T), function(x) read.csv(x)[,colns])
df_fixed <- do.call(rbind, lapply(df, function(x) x %>% group_by(Organism, GSE) %>% summarise(GSM = paste(GSM, collapse = ";"), .groups = "drop")))

write.csv(df_fixed, "data/original_data/1_dataset_curation/curated_GSE_GSM/1_checked_GSE_GSM.csv", row.names = F)
unique(df_fixed$Organism)
# [1] "Mus musculus"            "Homo sapiens"            "synthetic construct"     "Danio rerio"             "Callithrix jacchus"      "Escherichia coli"       
# [7] "Macaca mulatta"          "Drosophila melanogaster" "Macaca fascicularis"     "Mustela putorius furo"   "Mus" 

# "Mus" of GSE348619 was changed to "Mus musculus" as "Sample organism" attribute in the GEO web page says "Mus musculus"

df_fixed <- read.csv("data/original_data/1_dataset_curation/curated_GSE_GSM/1_checked_GSE_GSM.csv")
unique(df_fixed$Organism)
# [1] "Mus musculus"            "Homo sapiens"            "synthetic construct"     "Danio rerio"             "Callithrix jacchus"      "Escherichia coli"       
# [7] "Macaca mulatta"          "Drosophila melanogaster" "Macaca fascicularis"     "Mustela putorius furo"  


result <- lapply(
  list.files("~/Projects/Brain_Blast/data/original_data/1_dataset_curation/temp_langc", full.names = TRUE),
  function(x) {
    if (file.info(x)$size == 0) {
      return(NULL)
    } else {
      df <- read.csv(x)
      if (nrow(df) == 0) {
        return(NULL)
      } else {
        return(df)
      }
    }
  }
)
df_fixed <- lapply(result, function(x) {
  x[] <- lapply(x, as.character)
  x
})
df <- bind_rows(df_fixed)
df <- df[!duplicated(df$GSM), ]

write.csv(df, paste0("data/original_data/", sub.project, "/temp_manual/", STEP,  "_1_langchain_annotation_results_260930.csv"), row.names = F)





