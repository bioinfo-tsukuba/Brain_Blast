library(jsonlite)
library(dplyr)
library(igraph)
library(tidygraph)
library(ggplot2)
library(ggraph)
library(tidyr)
library(rvest)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"
STEP <- 6

setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/3_function_analysis.R"))


### 2026 Oct 14

# Downloaded / Already_exists GSMs whose source file is "filtered" -> Downloaded_but_filtered
# GSM titles never contain "filter" (0 / 14,000+), so supplementary file names in GEO are checked instead (no data DL)
# - GSM-level files: suppl/filelist.txt of each GSE (= contents of GSE_RAW.tar, names start with GSM ID)
# - GSMs without GSM-level files: GSE-level supplementary files (suppl/ directory listing)
# filtered = "filtered" (not "unfiltered") in a file name, and no "raw" / "unfiltered" alternative
# (if both exist, raw is used in 6_2_data_DL_other.R)
df <- read.csv(paste0("data/original_data/", sub.project, "/curated_GSE_GSM/single_paired_info_with_status.csv"))

.gse_suppl_url <- function(gse) paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/", sub("[0-9]{1,3}$", "nnn", gse), "/", gse, "/suppl/")
.gsm_level_files <- function(gse) {
  x <- tryCatch(suppressWarnings(readLines(paste0(.gse_suppl_url(gse), "filelist.txt"))), error = function(e) character(0))
  x <- strsplit(x[grepl("^File\t", x)], "\t")
  vapply(x, `[`, character(1), 2)
}
.gse_level_files <- function(gse) {
  x <- tryCatch(suppressWarnings(readLines(.gse_suppl_url(gse))), error = function(e) character(0))
  f <- unlist(regmatches(x, gregexpr('href="[^"/:]+"', x)))
  f <- gsub('^href="|"$', "", f)
  f[!grepl("_RAW\\.tar$|^filelist\\.txt$", f)]
}
.is_filtered <- function(fnames) {
  any(grepl("filtered", fnames, ignore.case = TRUE) & !grepl("unfiltered", fnames, ignore.case = TRUE)) &&
    !any(grepl("raw|unfiltered", fnames, ignore.case = TRUE))
}

target <- df$DL_status %in% c("Downloaded", "Already_exists")
df$Filtered_file <- NA

for (gse in unique(df$GSE[target])) {
  gsm_files <- .gsm_level_files(gse)
  gse_files <- NULL
  for (gsm in df$GSM[target & df$GSE == gse]) {
    fnames <- gsm_files[startsWith(gsm_files, paste0(gsm, "_"))]
    if (!length(fnames)) {
      if (is.null(gse_files)) gse_files <- .gse_level_files(gse)
      fnames <- gse_files
    }
    if (.is_filtered(fnames)) {
      i <- df$GSM == gsm
      df$DL_status[i] <- "Downloaded_but_filtered"
      df$Filtered_file[i] <- paste(grep("filtered", fnames, ignore.case = TRUE, value = TRUE), collapse = ";")
    }
  }
  message(gse, " done")
}

df$DL_status[df$GSM == "GSM8884136"] <- "No_count_data_available" # because the downloaded binary data was broken
# # # write.csv(df, paste0("data/original_data/", sub.project, "/curated_GSE_GSM/single_paired_info_with_status_and_filtered.csv"), row.names = F)


df <- read.csv(paste0("data/original_data/", sub.project, "/curated_GSE_GSM/single_paired_info_with_status_and_filtered.csv"))
table(df$DL_status)
# Already_exists                                         Downloaded                            Downloaded_but_filtered 
# 280                                              13596                                                218 
# No_count_data_available                                scRecounter_success Unknown_correspondence_between_GSM_and_cellbarcode 
# 49                                                412                                                 82 

colns <- c("GSE", "GSM", "GSE_link", "Study_link", "Study_title", "Region", "UBERON_ID", 
           "Sex", "Age", "scsn" , "Platform", "Strain", "Genotype", "Allele",
           "Generalized_genotype", "Condition", "Treatment", "Model", "Note")
d1 <- read.csv("data/original_data/1_dataset_curation/manually_annotated_data/4_261005_missed_GSEs.csv")[,colns]
d1 <- d1[!duplicated(d1$GSM), ]
d1 <- d1[!grepl("gemma_label=", d1$Note) | grepl("gemma_label=1", d1$Note), ]

artificial_gsm_3 <- d1 %>% filter(GSE == "GSE95315") %>% filter(as.numeric(Age) < 2 | as.numeric(Age) > 4)
artificial_gsm_3 <- artificial_gsm_3$GSM
artificial_gsm_4 <- d1 %>% filter(GSE == "GSE95315") %>% filter(as.numeric(Age) > 2 & as.numeric(Age) < 4)
artificial_gsm_4 <- artificial_gsm_4$GSM
artificial_gsm_5 <- d1 %>% filter(GSE == "GSE99888") %>% filter(as.numeric(Age) < 5)
artificial_gsm_5 <- artificial_gsm_5$GSM
artificial_gsm_6 <- d1 %>% filter(GSE == "GSE99888") %>% filter(as.numeric(Age) > 5)
artificial_gsm_6 <- artificial_gsm_6$GSM
artificial_gsm_7 <- d1 %>% filter(GSE == "GSE104323") %>% group_by(GSM) %>% mutate(group = which(Age == unique(d1$Age[d1$GSE == "GSE104323"])))

df$GSM[df$GSM %in% artificial_gsm_3] <- "GSM000003"
df$GSM[df$GSM %in% artificial_gsm_4] <- "GSM000004"
df$GSM[df$GSM %in% artificial_gsm_5] <- "GSM000005"
df$GSM[df$GSM %in% artificial_gsm_6] <- "GSM000006"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 1]] <- "GSM000007"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 2]] <- "GSM000008"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 3]] <- "GSM000009"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 4]] <- "GSM000010"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 5]] <- "GSM000011"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 6]] <- "GSM000012"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 7]] <- "GSM000013"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 8]] <- "GSM000014"

df <- df[!duplicated(df$GSM), ]

table(df$DL_status)
# Already_exists                                         Downloaded                            Downloaded_but_filtered 
# 280                                                951                                                218 
# No_count_data_available                                scRecounter_success Unknown_correspondence_between_GSM_and_cellbarcode 
# 49                                                414                                                 93 

df <- data.frame(GSM = c(nrow(df), 414, 280 + 951, 218, 49, 93),
                 Note = c("Total GSMs", "scRecounter success", "Raw count", "Filtered count", "No count data", "Unknown correspondence of\ncount data and GSM ID"))
write.csv(df, paste0("data/figure_data/", sub.project, "/6_DL_status_process_261003.csv"), row.names = F)



df <- read.csv(paste0("data/original_data/", sub.project, "/curated_GSE_GSM/single_paired_info_with_status_and_filtered.csv"))
table(df$DL_status)

colns <- c("GSE", "GSM", "GSE_link", "Study_link", "Study_title", "Region", "UBERON_ID", 
           "Sex", "Age", "scsn" , "Platform", "Strain", "Genotype", "Allele",
           "Generalized_genotype", "Condition", "Treatment", "Model", "Note")
d1 <- read.csv("data/original_data/1_dataset_curation/manually_annotated_data/4_261005_missed_GSEs.csv")[,colns]
d1 <- d1[!duplicated(d1$GSM), ]
d1 <- d1[!grepl("gemma_label=", d1$Note) | grepl("gemma_label=1", d1$Note), ]

artificial_gsm_3 <- d1 %>% filter(GSE == "GSE95315") %>% filter(as.numeric(Age) < 2 | as.numeric(Age) > 4)
artificial_gsm_3 <- artificial_gsm_3$GSM
artificial_gsm_4 <- d1 %>% filter(GSE == "GSE95315") %>% filter(as.numeric(Age) > 2 & as.numeric(Age) < 4)
artificial_gsm_4 <- artificial_gsm_4$GSM
artificial_gsm_5 <- d1 %>% filter(GSE == "GSE99888") %>% filter(as.numeric(Age) < 5)
artificial_gsm_5 <- artificial_gsm_5$GSM
artificial_gsm_6 <- d1 %>% filter(GSE == "GSE99888") %>% filter(as.numeric(Age) > 5)
artificial_gsm_6 <- artificial_gsm_6$GSM
artificial_gsm_7 <- d1 %>% filter(GSE == "GSE104323") %>% group_by(GSM) %>% mutate(group = which(Age == unique(d1$Age[d1$GSE == "GSE104323"])))

df$GSM[df$GSM %in% artificial_gsm_3] <- "GSM000003"
df$GSM[df$GSM %in% artificial_gsm_4] <- "GSM000004"
df$GSM[df$GSM %in% artificial_gsm_5] <- "GSM000005"
df$GSM[df$GSM %in% artificial_gsm_6] <- "GSM000006"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 1]] <- "GSM000007"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 2]] <- "GSM000008"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 3]] <- "GSM000009"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 4]] <- "GSM000010"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 5]] <- "GSM000011"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 6]] <- "GSM000012"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 7]] <- "GSM000013"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 8]] <- "GSM000014"

df <- df[!duplicated(df$GSM), ]
d4 <- read.csv(paste0("data/processed_data/", sub.project, "/4_2_10X_CH_WA_mouse_261003.csv"))
d4 <- d4[!duplicated(d4$GSM), ]

df <- df[order(df$GSM), ]
d4 <- d4[order(d4$GSM), ]
d4$DL_status <- ifelse(df$DL_status %in% c("Downloaded", "Downloaded_but_filtered", 
                                           "scRecounter_success", "Already_exists"),
                       "Target", "Non-target")
write.csv(d4, paste0("data/processed_data/", sub.project, "/", STEP, "_metadata_261003.csv"), row.names = F)



df <- read.csv(paste0("data/original_data/", sub.project, "/curated_GSE_GSM/single_paired_info_with_status_and_filtered.csv"))

colns <- c("GSE", "GSM", "GSE_link", "Study_link", "Study_title", "Region", "UBERON_ID", 
           "Sex", "Age", "scsn" , "Platform", "Strain", "Genotype", "Allele",
           "Generalized_genotype", "Condition", "Treatment", "Model", "Note")
d1 <- read.csv("data/original_data/1_dataset_curation/manually_annotated_data/4_261005_missed_GSEs.csv")[,colns]
d1 <- d1[!duplicated(d1$GSM), ]
d1 <- d1[!grepl("gemma_label=", d1$Note) | grepl("gemma_label=1", d1$Note), ]

artificial_gsm_3 <- d1 %>% filter(GSE == "GSE95315") %>% filter(as.numeric(Age) < 2 | as.numeric(Age) > 4)
artificial_gsm_3 <- artificial_gsm_3$GSM
artificial_gsm_4 <- d1 %>% filter(GSE == "GSE95315") %>% filter(as.numeric(Age) > 2 & as.numeric(Age) < 4)
artificial_gsm_4 <- artificial_gsm_4$GSM
artificial_gsm_5 <- d1 %>% filter(GSE == "GSE99888") %>% filter(as.numeric(Age) < 5)
artificial_gsm_5 <- artificial_gsm_5$GSM
artificial_gsm_6 <- d1 %>% filter(GSE == "GSE99888") %>% filter(as.numeric(Age) > 5)
artificial_gsm_6 <- artificial_gsm_6$GSM
artificial_gsm_7 <- d1 %>% filter(GSE == "GSE104323") %>% group_by(GSM) %>% mutate(group = which(Age == unique(d1$Age[d1$GSE == "GSE104323"])))

df$GSM[df$GSM %in% artificial_gsm_3] <- "GSM000003"
df$GSM[df$GSM %in% artificial_gsm_4] <- "GSM000004"
df$GSM[df$GSM %in% artificial_gsm_5] <- "GSM000005"
df$GSM[df$GSM %in% artificial_gsm_6] <- "GSM000006"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 1]] <- "GSM000007"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 2]] <- "GSM000008"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 3]] <- "GSM000009"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 4]] <- "GSM000010"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 5]] <- "GSM000011"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 6]] <- "GSM000012"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 7]] <- "GSM000013"
df$GSM[df$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 8]] <- "GSM000014"

df <- df[!duplicated(df$GSM), ]

table(df$DL_status)
d4 <- read.csv(paste0("data/figure_data/", sub.project, "/4_filter_process_261003.csv"))

df_gsm <- unique(df$GSM[df$DL_status %in% c("Downloaded_but_filtered", "Downloaded",
                                            "Already_exists", "scRecounter_success")])
df_gse <- unique(df$GSE[df$DL_status %in% c("Downloaded_but_filtered", "Downloaded",
                                            "Already_exists", "scRecounter_success")])
unique(df$GSM[!(df$DL_status %in% c("Downloaded_but_filtered", "Downloaded",
                                    "Already_exists", "scRecounter_success"))]) |> length() # 142
unique(df$GSE[!(df$DL_status %in% c("Downloaded_but_filtered", "Downloaded",
                                    "Already_exists", "scRecounter_success"))]) |> length() # 35
d4 <- rbind(d4, data.frame(GSE = length(df_gse), GSM = length(df_gsm), Note = "Count"))
write.csv(d4, paste0("data/figure_data/", sub.project, "/6_filter_process_261003.csv"), row.names = F)
d4
# GSE    GSM    Note
# 1 2249 171609 Curated
# 2 2103 160225   Mouse
# 3 1734  94538     LLM
# 4  611   5653     10X
# 5  496   3976 CTX/HIP
# 6  389   2005   WT/AD
# 7  360   1863   Count


d4 <- read.csv(paste0("data/processed_data/", sub.project, "/4_2_10X_CH_WA_mouse_261003.csv"))
d4 <- d4[!duplicated(d4$GSM), ]
d4 <- subset(d4, GSM %in% df_gsm)
write.csv(d4, paste0("data/processed_data/", sub.project, "/6_2_10X_CH_WA_mouse_261003.csv"), row.names = F)


target_gsms <- d4$GSM

colns <- c("GSE", "GSM", "GSE_link", "Study_link", "Study_title", "Region", "UBERON_ID", 
           "Sex", "Age", "scsn" , "Platform", "Strain", "Genotype", "Allele",
           "Generalized_genotype", "Condition", "Treatment", "Model", "Note")
d1 <- rbind(
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/1_annotated_results_250430.csv")[,colns],
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/2_annotated_results_scREAD_250518.csv")[,colns],
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/3_annotated_results_260930.csv")[,colns],
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/4_261005_missed_GSEs.csv")[,colns]
)
d1 <- d1[!duplicated(d1$GSM), ]
d1 <- d1[!grepl("gemma_label=", d1$Note) | grepl("gemma_label=1", d1$Note), ]

artificial_gsm_1 <- d1$GSM[grepl("COHORT_1", d1$Note)]
artificial_gsm_2 <- d1$GSM[grepl("COHORT_2", d1$Note)]
artificial_gsm_3 <- d1 %>% filter(GSE == "GSE95315") %>% filter(as.numeric(Age) < 2 | as.numeric(Age) > 4)
artificial_gsm_3 <- artificial_gsm_3$GSM
artificial_gsm_4 <- d1 %>% filter(GSE == "GSE95315") %>% filter(as.numeric(Age) > 2 & as.numeric(Age) < 4)
artificial_gsm_4 <- artificial_gsm_4$GSM
artificial_gsm_5 <- d1 %>% filter(GSE == "GSE99888") %>% filter(as.numeric(Age) < 5)
artificial_gsm_5 <- artificial_gsm_5$GSM
artificial_gsm_6 <- d1 %>% filter(GSE == "GSE99888") %>% filter(as.numeric(Age) > 5)
artificial_gsm_6 <- artificial_gsm_6$GSM
artificial_gsm_7 <- d1 %>% filter(GSE == "GSE104323") %>% group_by(GSM) %>% mutate(group = which(Age == unique(d1$Age[d1$GSE == "GSE104323"])))
d1$GSM[d1$GSM %in% artificial_gsm_1] <- "GSM000001"
d1$GSM[d1$GSM %in% artificial_gsm_2] <- "GSM000002"
d1$GSM[d1$GSM %in% artificial_gsm_3] <- "GSM000003"
d1$GSM[d1$GSM %in% artificial_gsm_4] <- "GSM000004"
d1$GSM[d1$GSM %in% artificial_gsm_5] <- "GSM000005"
d1$GSM[d1$GSM %in% artificial_gsm_6] <- "GSM000006"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 1]] <- "GSM000007"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 2]] <- "GSM000008"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 3]] <- "GSM000009"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 4]] <- "GSM000010"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 5]] <- "GSM000011"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 6]] <- "GSM000012"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 7]] <- "GSM000013"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 8]] <- "GSM000014"

d1 <- subset(d1, GSM %in% target_gsms)

d1_ub <- d1 %>% group_by(GSM) %>% summarise(UBERON_ID = unique(UBERON_ID))
uberons <- unlist(lapply(strsplit(d1_ub$UBERON_ID, ";"), unlist))
ont <- readRDS(paste0("data/processed_data/", sub.project,"/3_nervous-minimal_250428.rds"))

relationship <- read.csv(paste0("data/original_data/", sub.project, "/0_UBERON_pred_relationship_checked.csv"))
relationship <- subset(relationship, !is.na(Manual_check))

node_edge_df <- get_graph(ont, uberons, root_node = "UBERON:0000956")

node_edge_df$Mesoregion <- "Hippocampus"
node_edge_df$Mesoregion[grepl("area", node_edge_df$Label) | grepl("cortex", node_edge_df$Label)] <- "Cortex"
node_edge_df$Mesoregion[node_edge_df$Label == "retrosplenial region"] <- "Cortex"

write.csv(node_edge_df, paste0("data/figure_data/", sub.project, "/6_node_edge_target_UBERON_df_261005.csv"), row.names = F)
