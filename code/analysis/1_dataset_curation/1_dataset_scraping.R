library(httr)
library(dplyr)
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


# done in 2025 / May / 18
# add GSE in scREAD

d <- read.csv(paste0("data/original_data/", sub.project, "/temp_manual/1_annotated_CTX_HIP_250430.csv"))
gse <- unique(d$GSE)
scREAD_GSEs <- c("GSE98969", "GSE140510", "GSE140399", "GSE143758", "GSE141044", "GSE130626", "GSE103334", 
                 "GSE150358", "GSE142853", "GSE156183", "GSE160512", "GSE181786", "GSE153895", "GSE167497", 
                 "GSE140511", "GSE142267", "GSE110741", "GSE157985", "GSE160523", "GSE208683", "GSE178295", 
                 "GSE227445", "GSE245201", "GSE230240", "GSE233400", "GSE174265", "GSE189626", "GSE148612", "GSE218352")

scREAD_GSEs_untested <- setdiff(scREAD_GSEs, gse)

# start web scraping
df <- collect_scRNA_seq_data_information(GSE_IDs = scREAD_GSEs_untested, remove_superseries = T)


langc_df <- do.call(rbind, lapply(list.files(paste0("data/original_data/", sub.project, "/curated_GSE_langc"), full.names = T), function(x) {
  if (x %in% paste0("data/original_data/", sub.project, "/curated_GSE_langc/", scREAD_GSEs_untested, ".csv")) {
    read.csv(x)
  }
}))

write.csv(langc_df, paste0("data/original_data/", sub.project, "/temp_manual/1_scREAD_related_250518.csv"))



# done in 2025 / April / 30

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
df <- collect_scRNA_seq_data_information(and_terms, or_terms, from_year, to_year, max_ID, organism, include_GSM_in_query = T)

df <- lapply(list.files("~/Projects/Brain_Blast/data/original_data/1_dataset_curation/temp_GSE", full.names = T), read.csv)
df_fixed <- lapply(df, function(x) {
  x[] <- lapply(x, as.character)
  x
})
df <- bind_rows(df_fixed)

write.csv(df, paste0("data/original_data/", sub.project, "/temp_manual/", STEP,  "_curated_GSE.csv"), row.names = F)

df <- read.csv(paste0("data/original_data/", sub.project, "/temp_manual/1_curated_GSE.csv"))


checked_GSEs <- read.csv(paste0("data/original_data/", sub.project, "/curated_GSE_GSM/1_checked_GSE_GSM.csv"))
checked_GSEs <- rbind(checked_GSEs, df[, c("Organism", "GSE", "GSM")])
checked_GSEs <- checked_GSEs[!duplicated(checked_GSEs$GSE), ]
write.csv(checked_GSEs, paste0("data/original_data/", sub.project, "/curated_GSE_GSM/", STEP, "_checked_GSE_GSM.csv"), row.names = F)


df <- df[!duplicated(df$GSM), ]
df <- subset(df, Organism == "Mus musculus")
write.csv(df, paste0("data/original_data/", sub.project, "/temp_manual/", STEP, "_curated_GSE_unique_mouse.csv"), row.names = F)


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
curated_GSE <- read.csv(paste0("data/original_data/", sub.project, "/temp_manual/", STEP, "_curated_GSE_unique_mouse.csv"))


df <- df[order(df$GSM), ]
curated_GSE <- curated_GSE[order(curated_GSE$GSM), ]

all(df$GSM == curated_GSE$GSM)

df <- cbind(curated_GSE[, 1:5], df[, c(-1, -2, -7)])
df <- df[, c("GSE", "GSM",	"GSE_link", "Study_link", "Study_title", "Region", "Sex", "Age", "scsn", "Platform", "Strain", "Genotype", "Treatment",	"Model")]

write.csv(df, paste0("data/original_data/", sub.project, "/temp_manual/", STEP,  "_langchain_annotation_results.csv"), row.names = F)





# done in 2025 / April / 25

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
df <- collect_scRNA_seq_data_information(and_terms, or_terms, from_year, to_year, max_ID, organism, include_GSM_in_query = F)

# organism was like IC "-//IETF//DTD HTML 2.0//EN" ...
additional_df <- collect_scRNA_seq_data_information(GSE_IDs = c("GSE220477", "GSE235193"), exclude_GSE_existed = F)
df <- rbind(additional_df, df[-which(df$GSE %in% c("GSE220477", "GSE235193")), ])


df <- lapply(list.files("~/Projects/Brain_Blast/data/original_data/1_dataset_curation/temp_GSE", full.names = T), read.csv)
df_fixed <- lapply(df, function(x) {
  x[] <- lapply(x, as.character)
  x
})
df <- bind_rows(df_fixed)

write.csv(df, paste0("data/original_data/", sub.project, "/temp_manual/", STEP,  "_curated_GSE.csv"), row.names = F)

df <- read.csv(paste0("data/original_data/", sub.project, "/temp_manual/1_curated_GSE.csv"))


checked_GSEs <- df[, c("GSE", "GSM", "Organism")] %>% group_by(Organism, GSE) %>% summarise(GSM = paste(GSM, collapse = ";"))
write.csv(checked_GSEs, paste0("data/original_data/", sub.project, "/curated_GSE_GSM/", STEP, "_checked_GSE_GSM.csv"), row.names = F)


df <- df[!duplicated(df$GSM), ]
df <- subset(df, Organism == "Mus musculus")
write.csv(df, paste0("data/original_data/", sub.project, "/temp_manual/", STEP, "_curated_GSE_unique_mouse.csv"), row.names = F)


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
curated_GSE <- read.csv(paste0("data/original_data/", sub.project, "/temp_manual/", STEP, "_curated_GSE_unique_mouse.csv"))


df <- df[order(df$GSM), ]
curated_GSE <- curated_GSE[order(curated_GSE$GSM), ]

all(df$GSM == curated_GSE$GSM)

df <- cbind(curated_GSE[, 1:5], df[, c(-1, -2, -7)])
df <- df[, c("GSE", "GSM",	"GSE_link", "Study_link", "Study_title", "Region", "Sex", "Age", "scsn", "Platform", "Strain", "Genotype", "Treatment",	"Model")]

write.csv(df, paste0("data/original_data/", sub.project, "/temp_manual/", STEP,  "_langchain_annotation_results.csv"), row.names = F)




