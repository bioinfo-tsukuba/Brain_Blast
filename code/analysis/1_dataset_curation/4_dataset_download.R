# BiocManager::install("GEOquery")
# n
library(GEOquery)
library(xml2)

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"
STEP <- 4

setwd("~/Projects/Brain_Blast")


### May 18
gse <- c("GSE140399", "GSE140510", "GSE160523")
output_dir <- "~/brain_blast/0_GSE_temp"

for (i in 1 : length(gse)) {
  print(paste0(i, " / ", length(gse)))
  options(timeout = max(3600, getOption("timeout")))
  getGEOSuppFiles(gse[i], baseDir = output_dir)
}


### April 30

target_GSE <- read.csv(paste0("data/original_data/", sub.project, "/3_annotated_results_10X_CTX_HIP_WT_AD_250430.csv"))

# the output directory is outside the github directory as original data can be added in the future work
output_dir <- "~/brain_blast/0_GSE_temp"


gse <- unique(target_GSE$GSE)
gse <- setdiff(gse, c(list.files("~/brain_blast/All_GSE"), list.files(output_dir)))

for (i in 1 : length(gse)) {
  print(paste0(i, " / ", length(gse)))
  options(timeout = max(3600, getOption("timeout")))
  getGEOSuppFiles(gse[i], baseDir = output_dir)
}


# # download failed datasets and empty datasets again
gse <- unique(target_GSE$GSE)
all_gse <- list.files(output_dir)
all_gse_untested <- c()
for (folder in all_gse) {
  files_inside <- list.files(paste0(output_dir, "/", folder))

  if (length(files_inside) == 0) {
    all_gse_untested <- c(all_gse_untested, folder)
  }
}
all_gse <- list.files("~/brain_blast/All_GSE")
for (folder in all_gse) {
  files_inside <- list.files(paste0("~/brain_blast/All_GSE", "/", folder))
  
  if (length(files_inside) == 0) {
    all_gse_untested <- c(all_gse_untested, folder)
  }
}

test_gse <- unique(c(setdiff(gse, c(list.files(output_dir), list.files("~/brain_blast/All_GSE"))), intersect(gse, all_gse_untested)))

for (i in 1 : length(test_gse)) {
  print(paste0(i, " / ", length(test_gse)))
  options(timeout = max(3600, getOption("timeout")))
  getGEOSuppFiles(test_gse[i], baseDir = output_dir)
}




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


# individuals download
test_gse <- "GSE245367"
ftp_urls <- "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE245367&format=file&file=GSE245367%5Fhpc%2EL2%2Ecounts%2ERNA%2Etsv%2Egz"
destfile <- file.path(output_dir, test_gse, "GSE245367_hpc.L2.counts.RNA.tsv.gz")
download.file(ftp_urls, destfile = destfile, mode = "wb")
ftp_urls <- "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE245367&format=file&file=GSE245367%5Fhpc%2EL2%2Emetadata%2ERNA%2Etsv%2Egz"
destfile <- file.path(output_dir, test_gse, "GSE245367_hpc.L2.metadata.RNA.tsv.gz")
download.file(ftp_urls, destfile = destfile, mode = "wb")


