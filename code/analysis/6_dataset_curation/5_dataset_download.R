# BiocManager::install("GEOquery")
# n
library(GEOquery)
library(xml2)

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "6_dataset_curation"
setwd("~/Projects/Brain_Blast")

target_GSE <- read.csv(paste0("data/metadata/", sub.project, "/0_summarized_paper_list_AD_WT.csv"))
target_GSE <- subset(target_GSE, generalized_model %in% c("WT", "AD"))


# the output directory is outside the github directory as original data can be added in the future work
output_dir <- "~/brain_blast/0_GSE_temp"


gse <- unique(target_GSE$GSE)
gse <- setdiff(gse, list.files(output_dir))

for (i in 1 : length(gse)) {
  print(paste0(i, " / ", length(gse)))
  options(timeout = max(3600, getOption("timeout")))
  getGEOSuppFiles(gse[i], baseDir = output_dir)
}


# # download failed datasets and empty datasets again
# gse <- unique(target_GSE$GSE)
# all_gse <- list.files(output_dir)
# all_gse_untested <- c()
# for (folder in all_gse) {
#   files_inside <- list.files(paste0(output_dir, "/", folder))
#   
#   if (length(files_inside) == 0) {
#     all_gse_untested <- c(all_gse_untested, folder)
#   }
# }
# 
# test_gse <- unique(c(setdiff(gse, list.files(output_dir)), intersect(gse, all_gse_untested)))
# 
# for (i in 1 : length(test_gse)) {
#   print(paste0(i, " / ", length(test_gse)))
#   options(timeout = max(3600, getOption("timeout")))
#   getGEOSuppFiles(test_gse[i], baseDir = output_dir)
# }



# individuals download
test_gse <- "GSE133018"
ftp_urls <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133018/suppl/GSE133018_wt_snRNAseq_matrix.tar.gz"
file_names <- basename(ftp_urls)
dest_file <- file.path(output_dir, test_gse)
# フォルダがなければ作成
if (!dir.exists(dest_file)) {
  dir.create(dest_file, recursive = TRUE)
}
download.file(ftp_urls, destfile = file.path(dest_file, file_names), mode = "wb")


# individuals download
test_gse <- "GSE242153"
DL_through_xml(test_gse, "^/netmnt/ftp-geo-pubdata/volume44")

# individuals download
test_gse <- "GSE254104"
DL_through_xml(test_gse, convert_url = "^/netmnt/ftp-geo-pubdata6/volume45")

# individuals download
test_gse <- "GSE233363"
DL_through_xml(test_gse, "^/netmnt/ftp-geo-pubdata5/volume40")





