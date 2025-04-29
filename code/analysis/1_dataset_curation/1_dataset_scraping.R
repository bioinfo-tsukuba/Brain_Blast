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


df <- lapply(list.files("~/Projects/Brain_Blast/data/original_data/1_dataset_curation/temp_GSE", full.names = T), read.csv)
df_fixed <- lapply(df, function(x) {
  x[] <- lapply(x, as.character)
  x
})
df <- bind_rows(df_fixed)

write.csv(df, paste0("data/original_data/", sub.project, "/", STEP,  "_curated_GSE.csv"), row.names = F)

df <- read.csv(paste0("data/original_data/", sub.project, "/1_curated_GSE.csv"))
df <- df[!duplicated(df$GSM), ]
df <- subset(df, Organism == "Mus musculus")
write.csv(df, paste0("data/original_data/", sub.project, "/", STEP, "_curated_GSE_unique_mouse.csv"), row.names = F)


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
curated_GSE <- read.csv(paste0("data/original_data/", sub.project, "/", STEP, "_curated_GSE_unique_mouse.csv"))


df <- df[order(df$GSM), ]
curated_GSE <- curated_GSE[order(curated_GSE$GSM), ]

all(df$GSM == curated_GSE$GSM)

df <- cbind(curated_GSE[, 1:5], df[, c(-1, -2, -7)])
df <- df[, c("GSE", "GSM",	"GSE_link", "Study_link", "Study_title", "Region", "Sex", "Age", "scsn", "Platform", "Strain", "Genotype", "Treatment",	"Model")]

write.csv(df, paste0("data/original_data/", sub.project, "/", STEP,  "_langchain_annotation_results.csv"), row.names = F)



