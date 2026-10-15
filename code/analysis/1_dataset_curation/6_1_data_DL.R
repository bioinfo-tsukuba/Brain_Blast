# BiocManager::install("GEOquery")
# n
library(GEOquery)
library(data.table)
library(xml2)
library(Matrix)
library(R.utils)
library(rhdf5)

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"
STEP <- 6

setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

out_path <- paste0("data/original_data/", sub.project, "/GSM_data_temp")


### 2026 Oct 8

# scRecounter failed due to either url_not_found_error or url_resolved_but_not_submitted
# categories below were assigned by checking GEO supplementary file lists (2026 Oct 9)
# df_ori <- read.csv(paste0("data/original_data/", sub.project, "/curated_GSE_GSM/0_all_DL_status.csv"))
# df_sp <- read.csv("data/original_data/1_dataset_curation/curated_GSE_GSM/5_1_single_paired_info.csv")
# df_ori <- df_ori[order(df_ori$GSM),]
# df_sp <- df_sp[order(df_sp$GSM),]
# sum(df_ori$GSM == df_sp$GSM) == nrow(df_ori)
# df_ori$LibraryLayout  <- df_sp$LibraryLayout
# # # write.csv(df_ori, paste0("data/original_data/", sub.project, "/curated_GSE_GSM/single_paired_info_with_status.csv"), row.names = F)
df <- read.csv(paste0("data/original_data/", sub.project, "/curated_GSE_GSM/single_paired_info_with_status.csv"))


## barcodes / features (genes) / matrix at GSM level (standard names)
# GSE161132, GSE225554: target GSMs are RNA (other GSMs in the GSE are ATAC)
# GSE230333: 6 GSMs are bfm, but GSM7213984 and GSM7213986 are *_matrix.csv.gz (see gse_csv)
gse <- c("GSE180672", "GSE223423", "GSE218572", "GSE230451", "GSE273765", "GSE235193", "GSE235490", "GSE246090", "GSE253640", "GSE254104", "GSE261596", "GSE262778", "GSE263981", "GSE267933",
         "GSE268642", "GSE269499", "GSE271055", "GSE271563", "GSE273139", "GSE283187", "GSE285822", "GSE295653", "GSE300678", "GSE140399", "GSE233461", "GSE237816", "GSE242896", "GSE227515",
         "GSE140510", "GSE143796", "GSE150508", "GSE157985", "GSE158450", "GSE167013", "GSE167016", "GSE181021", "GSE181678", "GSE186216", "GSE189656", "GSE197360", "GSE202704", "GSE206368",
         "GSE212199", "GSE212351", "GSE212576", "GSE213446", "GSE214244", "GSE216766", "GSE216957", "GSE217960", "GSE218728", "GSE226207", "GSE226381", "GSE226382", "GSE226383", "GSE269482",
         "GSE161132", "GSE161224", "GSE161227", "GSE161230", "GSE162049", "GSE166261", "GSE169097", "GSE171393", "GSE173242", "GSE181527", "GSE182289", "GSE184437", "GSE198014", "GSE199885", 
         "GSE211340", "GSE214337", "GSE216643", "GSE217665", "GSE218613", "GSE225430", "GSE225554", "GSE225580", "GSE229129", "GSE230333", "GSE240381", "GSE240687", "GSE241553", "GSE263682", 
         "GSE235285", "GSE235619", "GSE237885", "GSE270139", "GSE270158", "GSE272098", "GSE274303", "GSE274338", "GSE274547", "GSE275354", "GSE276037", "GSE277487", "GSE278215", "GSE280655", 
         "GSE282390", "GSE284364", "GSE284797", "GSE285936", "GSE286188", "GSE287633", "GSE288531", "GSE289596", "GSE289654", "GSE289992", "GSE292137", "GSE292341", "GSE292715", "GSE301612",
         "GSE293205", "GSE293503", "GSE295428", "GSE295459", "GSE296523", "GSE298522", "GSE300408", "GSE308594", "GSE308748", "GSE309401", "GSE310324", "GSE311467", "GSE312790", "GSE313021", 
         "GSE314058", "GSE316011", "GSE316091", "GSE316124", "GSE317927", "GSE319173", "GSE325586", "GSE325730", "GSE313595", "GSE329326", "GSE329706", "GSE330161", "GSE331357", "GSE331441", 
         "GSE334405", "GSE343089")
gsms <- df$GSM[df$GSE %in% gse]
df <- get_bfm_per_gsm(gsms, df, out_path, skip_quiet = T)

# # # write.csv(df, paste0("data/original_data/", sub.project, "/curated_GSE_GSM/single_paired_info_with_status.csv"), row.names = F)

## typo
gse_typo <- c("GSE245201", "GSE261148", "GSE266468", "GSE221959", "GSE178257")
gse <- "GSE245201"
gsms <- df$GSM[df$GSE == gse]
df <- get_bfm_per_gsm(gsms, df, out_path, typo_f = "featutes", skip_quiet = T)
gse <- "GSE261148"
gsms <- df$GSM[df$GSE == gse]
df <- get_bfm_per_gsm(gsms, df, out_path, typo_m = "(rep1|rep2)\\.mtx", skip_quiet = T)
gse <- "GSE266468"
gsms <- df$GSM[df$GSE == gse]
df <- get_bfm_per_gsm(gsms, df, out_path, typo_b = "raw_barcodes", typo_f = "raw_features", typo_m = "raw_matrix", skip_quiet = T)
gse <- "GSE221959"
gsms <- df$GSM[df$GSE == gse]
df <- get_bfm_per_gsm(gsms, df, out_path, typo_m = "mtx", skip_quiet = T)
gse <- "GSE178257"
gsms <- df$GSM[df$GSE == gse]
df <- get_bfm_per_gsm(gsms, df, out_path, typo_b = "VCPFF-[0-9]+-barcodes", typo_f = "VCPFF-[0-9]+-features", typo_m = "VCPFF-[0-9]+-matrix", skip_quiet = T)
gse <- "GSE244355"
gsms <- df$GSM[df$GSE == gse]
df <- get_bfm_per_gsm(gsms, df, out_path, typo_b = "barcodes_m", typo_f = "features_m", typo_m = "matrix_m", skip_quiet = T)
gse <- c("GSE276009", "GSE279978")
gsms <- df$GSM[df$GSE %in% gse]
df <- get_bfm_per_gsm(gsms, df, out_path, typo_b = "Filtered_.*_barcodes", typo_f = "Filtered_.*_features", typo_m = "Filtered_.*_matrix", skip_quiet = T)
gse <- c("GSE293184", "GSE300207")
gsms <- df$GSM[df$GSE %in% gse]
df <- get_bfm_per_gsm(gsms, df, out_path, typo_m = "matrix\\.mtx", skip_quiet = T)
gse <- "GSE296091"
gsms <- df$GSM[df$GSE == gse]
df <- get_bfm_per_gsm(gsms, df, out_path, typo_f = "(features|ENT_5xFAD_2mo)", skip_quiet = T)
gse <- c("GSE308576", "GSE313126")
gsms <- df$GSM[df$GSE %in% gse]
df <- get_bfm_per_gsm(gsms, df, out_path, typo_b = "[^_]+-barcodes", typo_f = "[^_]+-genes", typo_m = "[^_]+-matrix", skip_quiet = T)



# Single end and there is cell ranger output in GEO

df_original <- read.csv("data/original_data/1_dataset_curation/curated_GSE_GSM/5_1_single_paired_info.csv")
df <- df_original
df$DL_status <- ""
# # # write.csv(df, paste0("data/original_data/", sub.project, "/curated_GSE_GSM/single_paired_info_with_status.csv"), row.names = F)

gse <- "GSE221702"
gsms <- df$GSM[df$GSE == gse]
df <- get_bfm_per_gsm(gsms, df, out_path)

gse <- "GSE124952"
gsms <- df$GSM[df$GSE == gse]
df <- get_bfm_per_gsm(gsms, df, out_path)

gse <- "GSE152715"
gsms <- df$GSM[df$GSE == gse]
df <- get_bfm_per_gsm(gsms, df, out_path)

gsms <- c("GSM8335715", "GSM7048562", "GSM6797788", "GSM3559979", "GSM5012427", "GSM5012428", "GSM5012429", "GSM5012431",
          "GSM4726599", "GSM4726601")
df <- get_bfm_per_gsm(gsms, df, out_path)

# # # write.csv(df, paste0("data/original_data/", sub.project, "/curated_GSE_GSM/single_paired_info_with_status.csv"), row.names = F)


# Single end but no cell ranger output in GEO

# "GSE185862", "GSE104323", "GSE95315", "GSE99888"

df <- GSE185862_process("GSE185862", out_path, df, chunk_size = 2000L)
df <- GSE104323_process("GSE104323", out_path, df)
df <- GSE95315_process("GSE95315", out_path, df)
df <- GSE99888_process("GSE99888", out_path, df)
df <- GSE173293_process("GSE173293", out_path, df)
df <- GSE127449_process("GSE127449", out_path, df)
df <- GSE127449_process("GSE127449", out_path, df)
df <- GSE314059_process("GSE314059", out_path, df)
df <- unknown_correspondence_between_GSM_and_cellbarcode("GSE312659", out_path, df)

# # # write.csv(df, paste0( "data/original_data/", sub.project, "/curated_GSE_GSM/single_paired_info_with_status.csv"), row.names = FALSE)

