BiocManager::install("GEOquery")
n
library(GEOquery)

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"

target_GSE <- read.csv(paste0("data/metadata/", sub.project, "/0_10X_mouse_cortex.csv"))
target_GSE <- subset(target_GSE, generalized_model %in% c("WT", "AD"))


# the output directory is outside the github directory as original data can be added in the future work
output_dir <- "~/brain_blast/All_GSE"


gse <- unique(target_GSE$GSE)
gse <- setdiff(gse, list.files(output_dir))

for (i in 1 : length(gse)) {
  print(paste0(i, " / ", length(gse)))
  options(timeout = max(3600, getOption("timeout")))
  getGEOSuppFiles(gse[i], baseDir = output_dir)
}


