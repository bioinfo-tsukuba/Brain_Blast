# BiocManager::install("GEOquery")
# n
library(GEOquery)
library(data.table)
library(xml2)
library(Matrix)
library(R.utils)
library(rhdf5)
options(timeout = 36000)

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"
STEP <- 6

setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

out_path <- paste0("data/original_data/", sub.project, "/GSM_data_temp")


### 2026 Oct 14

# GSMs in empty_GSMs.csv (171 GSMs, all PAIRED, bfm at GSM level in 6_1_data_DL.R) are
# "Downloaded" / "Downloaded_but_filtered" in single_paired_info_with_status_and_filtered.csv, but GSM_data_temp/<GSM> is empty
# -> status is reset and barcodes / features / matrix are downloaded again with the same settings as 6_1_data_DL.R
# Downloaded_but_filtered (GSE289992, GSE293184, GSE300207) is kept after the re-download (judged by GEO file names in 6_3)
status_csv <- paste0("data/original_data/", sub.project, "/curated_GSE_GSM/6_4_dataset_status.csv")

df <- read.csv(paste0("data/original_data/", sub.project, "/curated_GSE_GSM/single_paired_info_with_status_and_filtered.csv"))
empty <- read.csv(paste0("data/original_data/", sub.project, "/curated_GSE_GSM/empty_GSMs.csv"))

# only GSMs without complete barcodes / features / matrix are reset
target <- empty$GSM[!vapply(file.path(out_path, empty$GSM), .gse_complete, logical(1))]
ori_status <- setNames(df$DL_status[match(target, df$GSM)], target)
table(ori_status)
df$DL_status[df$GSM %in% target] <- ""
write.csv(df, status_csv, row.names = F)

target_gse <- function(gse) df$GSM[df$GSE %in% gse & df$GSM %in% target]

## standard names
gse_typo <- c("GSE293184", "GSE300207", "GSE296091", "GSE308576", "GSE313126")
gse <- setdiff(unique(empty$GSE), gse_typo)
df <- get_bfm_per_gsm(target_gse(gse), df, out_path, status_csv = status_csv)

## typo (same as 6_1_data_DL.R)
gse <- c("GSE293184", "GSE300207")
df <- get_bfm_per_gsm(target_gse(gse), df, out_path, typo_m = "matrix\\.mtx", status_csv = status_csv)
gse <- "GSE296091"
df <- get_bfm_per_gsm(target_gse(gse), df, out_path, typo_f = "(features|ENT_5xFAD_2mo)", status_csv = status_csv)
gse <- c("GSE308576", "GSE313126")
df <- get_bfm_per_gsm(target_gse(gse), df, out_path, typo_b = "[^_]+-barcodes", typo_f = "[^_]+-genes", typo_m = "[^_]+-matrix",
                      status_csv = status_csv)

## restore Downloaded_but_filtered
i <- df$GSM %in% names(ori_status)[ori_status == "Downloaded_but_filtered"] & df$DL_status %in% c("Downloaded", "Already_exists")
df$DL_status[i] <- "Downloaded_but_filtered"

# check that the directories are not empty anymore
ok <- vapply(file.path(out_path, target), .gse_complete, logical(1))
table(ok)
target[!ok]
table(df$DL_status[df$GSM %in% target])
table(df$DL_status)
write.csv(df, status_csv, row.names = F)


