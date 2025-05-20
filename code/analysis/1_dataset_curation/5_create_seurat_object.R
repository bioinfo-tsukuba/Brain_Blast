library(dplyr)
library(Seurat)
library(Matrix)
library(hdf5r)
library(rhdf5)
library(biomaRt)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"
STEP <- 5


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


# 2025 May 18

setwd("~/Projects/Brain_Blast")
metadata <- read.csv(paste0("data/original_data/", sub.project, "/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))

target_gses <- c("GSE140399", "GSE140510", "GSE160523")
target_df <- subset(metadata, GSE %in% target_gses)

setwd("~/brain_blast/0_GSE_temp")

target <- "GSE140399"
target_df$GSM[target_df$GSE == target] # "GSM4160643" "GSM4160645" "GSM4160647" "GSM4160649"


for (gsm in target_df$GSM[target_df$GSE == target]) {
  files <- list.files(target, full.names = T)[grepl(gsm, list.files(target, full.names = T))]
  dir.create(file.path(target, "temp"))
  file.copy(from = files[grepl("barcodes", files)], to = file.path(target, "temp", "barcodes.tsv.gz"))
  file.copy(from = files[grepl("genes", files)], to = file.path(target, "temp", "features.tsv.gz"))
  file.copy(from = files[grepl("matrix", files)], to = file.path(target, "temp", "matrix.mtx.gz"))
  
  d <- Read10X(file.path(target, "temp"))
  s <- CreateSeuratObject(d)
  print(gsm)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", gsm, "_original.rds"))
  
  unlink(file.path(target, "temp"), recursive = TRUE)
}



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE140510"
target_df$GSM[target_df$GSE == target] # "GSM4173504" "GSM4173505" "GSM4173506" "GSM4173510" "GSM4173511" "GSM4173512"


for (gsm in target_df$GSM[target_df$GSE == target]) {
  files <- list.files(target, full.names = T)[grepl(gsm, list.files(target, full.names = T))]
  dir.create(file.path(target, "temp"))
  file.copy(from = files[grepl("barcodes", files)], to = file.path(target, "temp", "barcodes.tsv.gz"))
  file.copy(from = files[grepl("features", files)], to = file.path(target, "temp", "features.tsv.gz"))
  file.copy(from = files[grepl("matrix", files)], to = file.path(target, "temp", "matrix.mtx.gz"))
  
  d <- Read10X(file.path(target, "temp"))
  s <- CreateSeuratObject(d)
  print(gsm)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", gsm, "_original.rds"))
  
  unlink(file.path(target, "temp"), recursive = TRUE)
}




setwd("~/brain_blast/0_GSE_temp")

target <- "GSE160523"
target_df$GSM[target_df$GSE == target] # "GSM4874797" "GSM4874796"

cells_gsm_df <- data.frame(GSM = c("GSM4874796", "GSM4874797"), cell_id = c("AD1", "AD2"))

con <- gzfile(list.files(target, full.names = T)[2], "rt")  # "rt" = read text mode
df <- read.table(con, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
close(con)
rownames(df) <- df$X
df <- df[, -1]

for (i in 1 : nrow(cells_gsm_df)) {
  d <- df[, grepl(cells_gsm_df$cell_id[i], colnames(df))]
  s <- CreateSeuratObject(d)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", cells_gsm_df$GSM[i], "_original.rds"))
}



# 2025 April 30

setwd("~/Projects/Brain_Blast")
metadata <- read.csv(paste0("data/original_data/", sub.project, "/3_annotated_results_10X_CTX_HIP_WT_AD_250430.csv"))

# obtain GSM of WT and AD which has not been converted
metadata$Age <- as.numeric(metadata$Age)
metadata <- subset(metadata, Age > 6)

# check which GSM is already converted to seurat objects


setwd("~/brain_blast/All_seurat_object")
file <- list.files()
gsms <- unlist(lapply(strsplit(file, "_"), function(x) x[2]))

target_df <- metadata[!(metadata$GSM %in% gsms), ]
target_gses <- intersect(target_df$GSE, list.files("~/brain_blast/0_GSE_temp"))
target_gsms <- target_df$GSM[target_df$GSE %in% target_gses]
target_gses
# [1] "GSE143758" "GSE169510" "GSE185182" "GSE185862" "GSE190800" "GSE220871" "GSE240975" "GSE245367" "GSE249268" "GSE250597"
# [11] "GSE278644"


### below done...


setwd("~/brain_blast/0_GSE_temp")

target <- "GSE185862"
target_df$GSM[target_df$GSE == target]
# "GSM5629156" "GSM5629157" "GSM5629158" "GSM5629159" "GSM5629160" "GSM5629161" "GSM5629162" "GSM5629163" "GSM5629166" "GSM5629169" "GSM5629170"
# "GSM5629171" "GSM5629172" "GSM5629173" "GSM5629174"
d <- h5ls(file.path(target, "GSE185862_expression_matrix_10x.hdf5"))
# Error in H5Fopen(file, flags = flags, fapl = fapl, native = native) : 
#   HDF5. File accessibility. Unable to open file.



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE278199"
target_df$GSM[target_df$GSE == target]
# [1] "GSM8541677" "GSM8541678" "GSM8541679" "GSM8541680" "GSM8541681" "GSM8541682"
# [7] "GSM8541683" "GSM8541684" "GSM8541685" "GSM8541686" "GSM8541687" "GSM8541688"
# [13] "GSM8541689" "GSM8541690" "GSM8541691"
d1 <- readRDS(list.files(target, full.names = T)[1])
d2 <- readRDS(list.files(target, full.names = T)[2])
prefix <- paste0(substr(colnames(d1), 1, 2), as.numeric(substr(colnames(d1), 3, 3)))
cells_gsm_df <- data.frame(GSM = paste0("GSM85416", 77 : 91), 
                           cell_id = c(paste0("N", 1:9, "NA"), paste0("N", 10:15)))
cell1 <- paste0(substr(colnames(d1), 1, 2), as.numeric(substr(colnames(d1), 3, 3)))
cell2 <- paste0(substr(colnames(d2), 1, 2), as.numeric(substr(colnames(d2), 3, 3)))
for (i in cells_gsm_df$GSM) {
  cell <- cells_gsm_df$cell_id[cells_gsm_df$GSM == i]
  d <- cbind(d1[, cell1 == cell], d2[, cell2 == cell])
  s <- CreateSeuratObject(d)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE285713"
target_df$GSM[target_df$GSE == target]
# [1] "GSM8707208" "GSM8707210" "GSM8707211" "GSM8707212" "GSM8707213" "GSM8707215"
# [7] "GSM8707216" "GSM8707217" "GSM8707219" "GSM8707220" "GSM8707221" "GSM8707223"
# [13] "GSM8707224" "GSM8707225" "GSM8707227" "GSM8707228" "GSM8707229" "GSM8707231"

cells_gsm_df <- data.frame(GSM = c("GSM8707208", "GSM8707209", paste0("GSM87072", 10 : 31)), 
                           cell_id = paste0("GEX_Bu-KAI-", 1:24))
for (i in target_df$GSM[target_df$GSE == target]) {
  f <- cells_gsm_df$cell_id[cells_gsm_df$GSM == i]
  d <- Read10X(file.path(target, f, "outs", "filtered_feature_bc_matrix"))
  s <- CreateSeuratObject(d)
  print(i)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}


setwd("~/brain_blast/0_GSE_temp")

target <- "GSE281007"
target_df$GSM[target_df$GSE == target] # "GSM8609230" "GSM8609232"
for (i in target_df$GSM[target_df$GSE == target]) {
  d <- Read10X_h5(list.files(file.path(target, i), full.names = T)[1])
  s <- CreateSeuratObject(d$`Gene Expression`)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE278644"
target_df$GSM[target_df$GSE == target] # "GSM8551859" "GSM8551861"

dir.create(file.path(target, "temp"))
file.copy(from = list.files(target, full.names = T)[grepl("barcodes", list.files(target))], to = file.path(target, "temp", "barcodes.tsv.gz"))
file.copy(from = list.files(target, full.names = T)[grepl("features", list.files(target))], to = file.path(target, "temp", "features.tsv.gz"))
file.copy(from = list.files(target, full.names = T)[grepl("matrix", list.files(target))], to = file.path(target, "temp", "matrix.mtx.gz"))

d <- Read10X(file.path(target, "temp"))
# Unknown links between GSM ID and cell ID 😠 😠 😠 😠 😠
# 4 x 4 sparse Matrix of class "dgCMatrix"
# AAACCCAAGCATCCCG-1 AAACCCAGTGCAGATG-1 AAACGAAAGAAAGCGA-1 AAACGAAAGTCACGCC-1
# Xkr4                    12                  .                  2                  9
# Gm1992                   2                  1                  .                  3
# Gm19938                  2                  1                  1                  .
# Gm37381                  .                  .                  .                  .
unlink(file.path(target, "temp"), recursive = TRUE)



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE271769"
target_df$GSM[target_df$GSE == target] # "GSM8384872" "GSM8384873" "GSM8384874" "GSM8384875"

for (i in target_df$GSM[target_df$GSE == target]) {
  d <- Read10X_h5(list.files(target, full.names = T)[grepl(i, list.files(target, full.names = T))])
  s <- CreateSeuratObject(d)
  print(i)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}


setwd("~/brain_blast/0_GSE_temp")

target <- "GSE270386"
target_df$GSM[target_df$GSE == target] # "GSM8341772" "GSM8341775"

for (i in target_df$GSM[target_df$GSE == target]) {
  d <- read.table(list.files(target, full.names = T)[grepl(i, list.files(target))], 
                  header = T, row.names = 1, sep = ",")
  s <- convert_matrix_rownames(d)
  print(i)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE270385"
target_df$GSM[target_df$GSE == target] # "GSM8341613"
d <- read.table(list.files(target, full.names = T)[1], header = T, row.names = 1, sep = ",")
s <- convert_matrix_rownames(d)
saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_GSM8341613_original.rds"))



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE261436"
target_df$GSM[target_df$GSE == target]
# [1] "GSM8144093" "GSM8144094" "GSM8144095" "GSM8144096" "GSM8144097" "GSM8144098" "GSM8144099" "GSM8144100" "GSM8144101" "GSM8144102" "GSM8144103"
# [12] "GSM8144104" "GSM8144105" "GSM8144106" "GSM8144107" "GSM8144108" "GSM8144109" "GSM8144110" "GSM8144111" "GSM8144112" "GSM8144113"
for (i in target_df$GSM[target_df$GSE == target]) {
  d <- Read10X_h5(list.files(target, full.names = T)[grepl(i, list.files(target, full.names = T)) & grepl("raw", list.files(target, full.names = T))])
  s <- CreateSeuratObject(d)
  print(i)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE256140"
target_df$GSM[target_df$GSE == target] # "GSM8086289" "GSM8086290" "GSM8086291" "GSM8086292"
meta <- read.table(list.files(target, full.names = T)[4])

dir.create(file.path(target, "temp"))
file.copy(from = list.files(target, full.names = T)[grepl("barcodes", list.files(target))], to = file.path(target, "temp", "barcodes.tsv.gz"))
file.copy(from = list.files(target, full.names = T)[grepl("features", list.files(target))], to = file.path(target, "temp", "features.tsv.gz"))
file.copy(from = list.files(target, full.names = T)[grepl("matrix", list.files(target))], to = file.path(target, "temp", "matrix.mtx.gz"))

cells_gsm_df <- data.frame(GSM = paste0("GSM80862", 89 : 92), cell_id = c("CS_A1", "CS_A2", "CS_A5", "CS_A6"))
d <- Read10X(file.path(target, "temp"))

for (i in 1 : nrow(cells_gsm_df)) {
  s <- CreateSeuratObject(d[, grepl(cells_gsm_df$cell_id[i], colnames(d))])
  print(cells_gsm_df$GSM[i])
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", cells_gsm_df$GSM[i], "_original.rds"))
}

unlink(file.path(target, "temp"), recursive = TRUE)



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE250597"
target_df$GSM[target_df$GSE == target] # "GSM7982530" "GSM7982533"
d <- read.table(list.files(target, full.names = T)[5], header = T, row.names = 1, sep = ",")
# Unknown links between GSM ID and cell ID 😠 😠 😠 😠 😠


setwd("~/brain_blast/0_GSE_temp")

target <- "GSE249268"
target_df$GSM[target_df$GSE == target] # "GSM7932618" "GSM7932619" "GSM7932620" "GSM7932621" "GSM7932622" "GSM7932623" "GSM7932624" "GSM7932625" "GSM7932626" "GSM7932627" "GSM7932628" "GSM7932629" "GSM7932630" "GSM7932631"
d <- readRDS(list.files(target, full.names = T)[3])
# Loading required package: monocle3
# Error in .requirePackage(package) : 
#   unable to find required package ‘monocle3’
# In addition: Warning message:
#   In library(package, lib.loc = lib.loc, character.only = TRUE, logical.return = TRUE,  :
#                there is no package called ‘monocle3’
#              Loading required package: monocle3


setwd("~/brain_blast/0_GSE_temp")

target <- "GSE245367"
target_df$GSM[target_df$GSE == target] # "GSM7841383" "GSM7841384" "GSM7841385" "GSM7841386"
d <- read.table(list.files(target, full.names = T)[1], header = T, row.names = 1)

# 68 cells for 4 datasets? and Unknown links between GSM ID and cell ID 😠 😠 😠 😠 😠



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE240975"
target_df$GSM[target_df$GSE == target] # GSM7713236
# Error in fixupDN.if.valid(value, x@Dim) : 
#   length of Dimnames[[1]] (14575) is not equal to Dim[1] (32285)
# In addition: Warning message:
#   In data.table::fread(ifelse(test = pre_ver_3, yes = gene.loc, no = features.loc),  :
#                          Discarded single-line footer: <<ENSMUSG00000031616	E>>



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE239477"
target_df$GSM[target_df$GSE == target]
# [1] "GSM7665862" "GSM7665864" "GSM7665866" "GSM7665868" "GSM7665870" "GSM7665872" "GSM7665874" "GSM7665876" "GSM7665878" "GSM7665888"
# [11] "GSM7665880" "GSM7665882" "GSM7665884" "GSM7665885" "GSM7665886" "GSM7665887" "GSM7665890" "GSM7665892" "GSM7665894" "GSM7665896"
# [21] "GSM7665898" "GSM7665900" "GSM7665902" "GSM7665904" "GSM7665906" "GSM7665913" "GSM7665915" "GSM7665917" "GSM7665919" "GSM7665921"
# [31] "GSM7665923" "GSM7665925" "GSM7665927" "GSM7665929"
cells_gsm_df <- data.frame(GSM = c(paste0("GSM76658", seq(62, 82, 2)),
                                   paste0("GSM76658", 84:87),
                                   paste0("GSM7665", seq(888, 908, 2)),
                                   paste0("GSM7665", 910:912),
                                   paste0("GSM7665", seq(913, 933, 2))),
                           cell_id = c("A0_", "A1_", "A2_", "A3_", "A4_", "A6_", "A9_", "A10_", "A11_", "A1W_", "A2W_",
                                       "A3W_", "A4W_", "A5W_", "A6W_",
                                       "P1_", "P2_", "P4_", "P5_", "P6_", "P7_", "P8_", "P9_", "P10_", "P11_", "P1W_",
                                       "P4W_", "P5W_", "P6W_",
                                       "T1_", "T4_", "T5_", "T6_", "T7_", "N1_", "N4_", "N6_", "N7_", "N2W_", "N6W_"))
for (i in 1 : nrow(cells_gsm_df)) {
  d <- Read10X_h5(list.files(target, full.names = T)[grepl(cells_gsm_df$cell_id[i], list.files(target))])
  if (length(d) == 2) {
    s <- CreateSeuratObject(d$`Gene Expression`)
  } else {
    s <- CreateSeuratObject(d)
  }
  print(cells_gsm_df$GSM[i])
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", cells_gsm_df$GSM[i], "_original.rds"))
}



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE234278"
target_df$GSM[target_df$GSE == target] # "GSM7461484" "GSM7461485" "GSM7461486" "GSM7461487" "GSM7461488" "GSM7461489" "GSM7461490" "GSM7461491"
for (i in 1 : length(list.files(target))) {
  d <- Read10X(file.path(target, list.files(target)[i]))
  s <- CreateSeuratObject(d)
  print(target_df$GSM[target_df$GSE == target][i])
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", target_df$GSM[target_df$GSE == target][i], "_original.rds"))
}



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE229259"
target_df$GSM[target_df$GSE == target] # "GSM7157739" "GSM7157740"
for (i in target_df$GSM[target_df$GSE == target]) {
  d <- Read10X_h5(list.files(target, full.names = T)[grepl(i, list.files(target, full.names = T))])
  s <- CreateSeuratObject(d)
  print(i)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}


setwd("~/brain_blast/0_GSE_temp")

target <- "GSE227313"
target_df$GSM[target_df$GSE == target] # "GSM7096192" "GSM7096193" "GSM7096194" "GSM7096195" "GSM7096196" "GSM7096197" "GSM7096198" "GSM7096199"
for (i in target_df$GSM[target_df$GSE == target]) {
  d <- Read10X_h5(list.files(target, full.names = T)[grepl(i, list.files(target, full.names = T))])
  s <- CreateSeuratObject(d)
  print(i)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE220871"
target_df$GSM[target_df$GSE == target] # "GSM6824894"
# difficult to integrate csv files


setwd("~/brain_blast/0_GSE_temp")

target <- "GSE190800"
target_df$GSM[target_df$GSE == target] # "GSM5732193" "GSM5732194"
d <- Read10X(target)
## Unknown links between GSM ID and cell ID 😠 😠 😠 😠 😠
# > d[1:4,1:4]
# 4 x 4 sparse Matrix of class "dgCMatrix"
# AAACCTGAGGCTCTTA-1 AAACCTGAGGGAAACA-1 AAACCTGAGTGGTCCC-1 AAACCTGCAAGACGTG-1
# Xkr4                     2                  5                  4                  .
# Gm1992                   .                  .                  .                  .
# Gm37381                  .                  .                  .                  .
# Rp1                      .                  .                  .                  .



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE185182"
target_df$GSM[target_df$GSE == target] # "GSM5607464" "GSM5607465" "GSM5607466" "GSM5607467" "GSM5607468" "GSM5607469" "GSM5607470" "GSM5607471" "GSM5607472" "GSM5607473"
d <- Read10X(target)
## Unknown links between GSM ID and cell ID 😠 😠 😠 😠 😠
# > d[1:4,1:4]
# 4 x 4 sparse Matrix of class "dgCMatrix"
# AAACCCAAGATGCGAC-1 AAACCCAAGCGTGCCT-1 AAACCCATCGTAATGC-1 AAACGAATCATTACGG-1
# Xkr4                    3                  5                  .                  9
# Rp1                     .                  .                  .                  .
# Sox17                   .                  .                  .                  .
# Mrpl15                  .                  .                  .                  .


setwd("~/brain_blast/0_GSE_temp")

target <- "GSE190399"
target_df$GSM[target_df$GSE == target] # "GSM5723101" "GSM5723102" "GSM5723103"
for (i in target_df$GSM[target_df$GSE == target]) {
  d <- read.table(list.files(target, full.names = T)[grepl(i, list.files(target, full.names = T))], header = T, row.names = 1, sep = ",")
  s <- CreateSeuratObject(d)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}


setwd("~/brain_blast/0_GSE_temp")

target <- "GSE187332"
target_df$GSM[target_df$GSE == target] # "GSM5667890" "GSM5667891" "GSM5667892" "GSM5667893" "GSM5667894" "GSM5667895" "GSM5667896" "GSM5667897" "GSM5667898" "GSM5667899" "GSM5667900" "GSM5667901" 
d <- readRDS(file.path(target, paste0(target, "_DH_final_seurat_object.RDS")))
d@images <- list()
cells_gsm_df <- data.frame(GSM = paste0("GSM56678", 90 : 95), cell_id = unique(d$orig.ident))
for (i in 1 : nrow(cells_gsm_df)) {
  s <- subset(d, orig.ident == cells_gsm_df$cell_id[i])
  s <- CreateSeuratObject(s@assays$RNA@counts)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", cells_gsm_df$GSM[i], "_original.rds"))
}
d <- readRDS(file.path(target, paste0(target, "_FC_final_seurat_object.RDS")))
d@images <- list()
cells_gsm_df <- data.frame(GSM = paste0("GSM5667", 896 : 901), cell_id = unique(d$orig.ident))
for (i in 1 : nrow(cells_gsm_df)) {
  s <- subset(d, orig.ident == cells_gsm_df$cell_id[i])
  s <- CreateSeuratObject(s@assays$RNA@counts)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", cells_gsm_df$GSM[i], "_original.rds"))
}



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE183042"
target_df$GSM[target_df$GSE == target] # "GSM5550059" "GSM5550060" "GSM5550061"

for (gsm in target_df$GSM[target_df$GSE == target]) {
  print(gsm)
  d <- read.table(list.files(target, full.names = T)[grepl(gsm, list.files(target, full.names = T))], header = T, row.names = 1)
  s <- CreateSeuratObject(d)
  saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", gsm, "_original.rds"))
}




setwd("~/brain_blast/0_GSE_temp")

target <- "GSE181786"
target_df$GSM[target_df$GSE == target] # "GSM5511340" "GSM5511341" "GSM5511342" "GSM5511343" "GSM5511344" "GSM5511345" "GSM5511346" "GSM5511347" "GSM5511348" "GSM5511349" "GSM5511350"
convert_gz_table(target, target_df$GSM[target_df$GSE == target])



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE171986"
target_df$GSM[target_df$GSE == target] # "GSM5239405"
d <- read.table(list.files(target, full.names = T)[4], header = T, row.names = 1)
gene <- d$GeneName
d <- d[, -1]
rownames(d) <- gene
s <- CreateSeuratObject(d)
saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_GSM5239405_original.rds"))


setwd("~/brain_blast/0_GSE_temp")

target <- "GSE169510"
target_df$GSM[target_df$GSE == target] # "GSM5208043" "GSM5208045"
d <- readRDS(list.files(target, full.names = T))
# > d@assays@data@listData[["counts"]][1:4,1:4]
# 4 x 4 sparse Matrix of class "dgCMatrix"
# 1_AAACCCAGTAGTGGCA-1 1_AAACCCAGTATGTCCA-1 1_AAACGAAAGAGCTGAC-1 1_AAACGAACAACTGAAA-1
# ENSMUSG00000051951                   21                    5                    1                    5
# ENSMUSG00000089699                    5                    .                    .                    .
# ENSMUSG00000025900                    .                    .                    .                    .
# ENSMUSG00000025902                    .                    .                    .                    .
## Unknown links between GSM ID and cell ID 😠 😠 😠 😠 😠


setwd("~/brain_blast/0_GSE_temp")

target <- "GSE164782"
target_df$GSM[target_df$GSE == target] # GSM5018614
d <- Read10X("GSE164782/wt_cortex_filtered_feature_bc_matrix")
s <- CreateSeuratObject(d)
saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_GSM5018614_original.rds"))




setwd("~/brain_blast/0_GSE_temp")

target <- "GSE147262"
target_df$GSM[target_df$GSE == target] # "GSM4422855"
d <- Read10X("GSE147262/C-SynCre.Il17raflfl")
s <- CreateSeuratObject(d)
saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_GSM4422855_original.rds"))


setwd("~/brain_blast/0_GSE_temp")

target <- "GSE143758"
target_df$GSM[target_df$GSE == target]# "GSM4276891" "GSM4276892" "GSM4276901" "GSM4276902" "GSM4276903" "GSM4276916" "GSM4276917" "GSM4276918" "GSM4276919"

d <- read.table(
  list.files(target, full.names = TRUE)[3],
  header = TRUE,
  row.names = 1,
  sep = "\t"
)

prefix <- colnames(d)
prefix <- unlist(lapply(strsplit(prefix, "_"), function(x) paste0(x[1], "_", x[2])))
## Unknown links between GSM ID and cell ID 😠 😠 😠 😠 😠


d <- read.table(list.files(target, full.names = T)[1], header = T, row.names = 1, sep = ";")
prefix <- colnames(d)

prefix <- unlist(lapply(strsplit(prefix, "_"), function(x) paste0(x[1], "_", x[2])))
# GSM42769 16: AD343; 17: AD135; 18: WT341; 19: WT124
cells_gsm_df <- data.frame(GSM = paste0("GSM42769", 16 : 19),
                           cell_id = c("AD343", "AD135", "WT341", "WT124"))

for (i in 1:nrow(cells_gsm_df)) {
  so <- CreateSeuratObject(d[, grepl(cells_gsm_df$cell_id[i], colnames(d))])
  print(paste0(target, "_", cells_gsm_df$GSM[i], "_original.rds"))
  saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", cells_gsm_df$GSM[i], "_original.rds"))
}



target <- "GSE138381"
target_df$GSM[target_df$GSE == target] # "GSM4308545"

d <- read.table(file.path(target, list.files(target)[2]), header = T, row.names = 1)
s <- CreateSeuratObject(d)
saveRDS(s, paste0("~/brain_blast/All_seurat_object/", target, "_", "GSM4308545", "_original.rds"))



setwd("~/brain_blast/All_seurat_object")
file <- list.files()
gsms <- unlist(lapply(strsplit(file, "_"), function(x) x[2]))

target_df <- metadata[!(metadata$GSM %in% gsms), ]
target_gses <- intersect(target_df$GSE, list.files("~/brain_blast/0_GSE_temp"))
target_gsms <- target_df$GSM[target_df$GSE %in% target_gses]
target_gses
# [1] "GSE138381" "GSE143758" "GSE145708" "GSE147262" "GSE152210" "GSE164782" "GSE169510" "GSE171393" "GSE171986" "GSE181021" "GSE181786" "GSE182289"
# [13] "GSE183042" "GSE185182" "GSE185862" "GSE187332" "GSE189656" "GSE190399" "GSE190800" "GSE198027" "GSE206368" "GSE210172" "GSE214244" "GSE220871"
# [25] "GSE221702" "GSE227313" "GSE229259" "GSE234278" "GSE235490" "GSE239477" "GSE240975" "GSE241553" "GSE245367" "GSE249268" "GSE250597" "GSE256140"
# [37] "GSE256417" "GSE261436" "GSE263682" "GSE267764" "GSE267933" "GSE269499" "GSE270385" "GSE270386" "GSE271769" "GSE272813" "GSE278199" "GSE278644"
# [49] "GSE281007" "GSE283187" "GSE285713" "GSE285822"


setwd("~/brain_blast/0_GSE_temp")

all_files <- c()
for (i in target_gses) {
  all_files <- c(all_files, list.files(i, full.names = T))
}

all_gsm_files <- all_files[grepl("matrix.mtx.gz", all_files)]

for (gsm in target_gsms) {
  
  # 一時フォルダを作成
  dir_path <- "temp_folder"
  dir.create(dir_path)
  
  tryCatch({
    if (any(grepl(gsm, all_gsm_files))) {
      files <- all_files[grepl(gsm, all_files)]
      
      cell <- files[grepl("barcode", files)]
      gene <- files[grepl("features", files) | grepl("genes.tsv", files)]
      count <- files[grepl("matrix.mtx", files)]
      
      if (length(cell) == 1 & length(gene) == 1 & length(count) == 1) {
        gse <- strsplit(cell, "/")[[1]][1]
        
        
        # 作業内容（例：ファイルを作るなど）
        file.copy(from = cell, to = "temp_folder/barcodes.tsv.gz")
        file.copy(from = gene, to = "temp_folder/features.tsv.gz")
        file.copy(from = count, to = "temp_folder/matrix.mtx.gz")
        
        d <- Read10X(dir_path)
        s <- CreateSeuratObject(d)
        print(gsm)
        saveRDS(s, paste0("~/brain_blast/All_seurat_object/", gse, "_", gsm, "_original.rds"))
      }
    }
    
    # フォルダごと削除
    unlink(dir_path, recursive = TRUE)
    
  }, error = function(e) {
    
    # フォルダごと削除
    unlink(dir_path, recursive = TRUE)
    
    cat("Error in ", gsm, " in ", target, ":", conditionMessage(e), "\n")
  })
}



setwd("~/brain_blast/0_GSE_temp")

target <- "GSE159768"
target_gsms[target_gses == target] # "GSM4844255" "GSM4844256" "GSM4844257" "GSM4844258" "GSM4844259" "GSM4844260" "GSM4844261"
# data <- barcodes_features_matrix(target, barcodes = "GSE159768_barcodes.tsv", features = "GSE159768_features.tsv", matrix = "GSE159768_matrix.mtx")

# > head(colnames(data))
# [1] "AAACCCACAGTTTCAG-1" "AAACCCAGTTAGGGTG-1" "AAACGAAAGTGCCAGA-1" "AAACGAATCTGGCCAG-1" "AAACGCTAGAGTTGCG-1" "AAACGCTCACTCCGAG-1"
# > tail(colnames(data))
# [1] "TTTGGTTGTTGTGTAC-8" "TTTGGTTTCTGTACAG-8" "TTTGTTGAGGTCGACA-8" "TTTGTTGGTCGGAAAC-8" "TTTGTTGTCCGTGCGA-8" "TTTGTTGTCCGTTTCG-8"

## Unknown links between GSM ID and cell ID 😠 😠 😠 😠 😠

target <- "GSE180138"
target_gsms[target_gses == target] # "GSM5454316" "GSM5454317" "GSM5454318" "GSM5454319" "GSM5454320" "GSM5454321" "GSM5454322" "GSM5454323" "GSM5454324" "GSM5454325" "GSM5454326" "GSM5454327" "GSM5454328" "GSM5454329" "GSM5454330" "GSM5454331"
# data <- barcodes_features_matrix(target, barcodes = "barcodes.tsv", features = "features.tsv", matrix = "matrix.mtx")
# > head(colnames(data))
# [1] "AAACCCAGTAATGATG-1" "AAACCCATCAGAATAG-1" "AAACGAATCGGAATGG-1" "AAACGCTCAACACGAG-1" "AAACGCTCATGGGAAC-1" "AAACGCTGTACGTGAG-1"
# > tail(colnames(data))
# [1] "TTTGGAGAGGAGAATG-1" "TTTGGAGGTTGCCGAC-1" "TTTGGTTCATCACAGT-1" "TTTGTTGAGGGTACGT-1" "TTTGTTGGTACTGCGC-1" "TTTGTTGTCCCGTTCA-1"
## Unknown links between GSM ID and cell ID 😠 😠 😠 😠 😠
# > dim(data)
# [1] 24800  1941
## very less number of cells, although there are > 16 GSM IDs

target <- "GSE182762"
target_gsms[target_gses == target] # "GSM5536423" "GSM5536424" "GSM5536425"
# h5 data
# data <- Read10X_h5(file.path(target, list.files(target)))
# > head(colnames(so))
# [1] "AAACCCACAAACTAGA-1" "AAACCCACACCCGTAG-1" "AAACCCAGTAATGTGA-1" "AAACCCAGTGTTGATC-1" "AAACCCAGTTCGCGTG-1" "AAACCCATCGGTAACT-1"
# > tail(colnames(so))
# [1] "TTTGTTGCATTATGCG-6" "TTTGTTGCATTGCCTC-6" "TTTGTTGGTCATCCGG-6" "TTTGTTGGTGCTTATG-6" "TTTGTTGTCCACGTCT-6" "TTTGTTGTCGTCACCT-6"
## Unknown links between GSM ID and cell ID 😠 😠 😠 😠 😠

target <- "GSE182764"
target_gsms[target_gses == target] # "GSM5536432" "GSM5536433" "GSM5536434"
# h5 data
# h5ls(file.path(target, "GSE182764_filtered_feature_bc_matrix.h5"))
# so <- Read10X_h5(file.path(target, "GSE182764_raw_feature_bc_matrix.h5"))
# > dim(so)
# [1]    32285 40769280
# > head(colnames(so))
# [1] "AAACCCACAAACTAGA-1" "AAACCCACACCCGTAG-1" "AAACCCAGTAATGTGA-1" "AAACCCAGTGTTGATC-1" "AAACCCAGTTCGCGTG-1" "AAACCCATCGGTAACT-1"
# > tail(colnames(so))
# [1] "TTTGTTGCATTATGCG-6" "TTTGTTGCATTGCCTC-6" "TTTGTTGGTCATCCGG-6" "TTTGTTGGTGCTTATG-6" "TTTGTTGTCCACGTCT-6" "TTTGTTGTCGTCACCT-6"
## Unknown links between GSM ID and cell ID 😠 😠 😠 😠 😠


setwd("~/brain_blast/0_GSE_temp")

target <- "GSE142267"
target_gsms[target_gses == target] # "GSM4224441" "GSM4224442" "GSM4224443" "GSM4224444" "GSM4224445" "GSM4224436" "GSM4224437" "GSM4224438" "GSM4224439" "GSM4224440"

# cannot read pkl (pickle) in R directly, go Python (6_0_convert_pkl_to_h5.ipynb)

tryCatch({
  target <- "GSE142267"
  target_gsms[target_gses == target] # "GSM4224441" "GSM4224442" "GSM4224443" "GSM4224444" "GSM4224445" "GSM4224436" "GSM4224437" "GSM4224438" "GSM4224439" "GSM4224440"
  # h5 data
  for (i in target_gsms[target_gses == target]) {
    f <- list.files(file.path(target))
    data <- h5read(file.path(target, f[grepl(i, f) & grepl("h5", f)]), name = "counts")
    genes <- data$axis1
    cells <- data$axis0
    
    data <- t(data$block0_values)
    colnames(data) <- cells
    rownames(data) <- genes
    
    duplicated_genes <- unique(genes[duplicated(genes)])
    rm_location <- c()
    if (length(duplicated_genes) > 0) {
      for (gene in duplicated_genes) {
        location <- which(genes == gene)
        c <- apply(data[location, ], 2, sum)
        data[location[1], ] <- c
        rm_location <- c(rm_location, location[-1])
      }
      data <- data[-rm_location, ]
    }
    
    so <- CreateSeuratObject(data)
    print(paste0(target, "_", i))
    saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
  }
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE221959"
  target_gsms[target_gses == target]
  # [1] "GSM6910767" "GSM6910768" "GSM6910769" "GSM6910770" "GSM6910771" "GSM6910772" "GSM6910773" "GSM6910774" "GSM6910775" "GSM6910776" "GSM6910777" "GSM6910778" "GSM6910779"
  # [14] "GSM6910780" "GSM6910795" "GSM6910796" "GSM6910797" "GSM6910798" "GSM6910799" "GSM6910800" "GSM6910801" "GSM6910802" "GSM6910803" "GSM6910804" "GSM6910805" "GSM6910806"
  # [27] "GSM6910754" "GSM6910755" "GSM6910756" "GSM6910757" "GSM6910758" "GSM6910759" "GSM6910760" "GSM6910761" "GSM6910762" "GSM6910763" "GSM6910764" "GSM6910765" "GSM6910766"
  # [40] "GSM6910781" "GSM6910782" "GSM6910783" "GSM6910784" "GSM6910785" "GSM6910786" "GSM6910787" "GSM6910788" "GSM6910789" "GSM6910790" "GSM6910791" "GSM6910792" "GSM6910793"
  # [53] "GSM6910794"
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target], matrix_char = "mtx")
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE242153"
  target_gsms[target_gses == target] # "GSM7749729" "GSM7749730" "GSM7749731" "GSM7749732" "GSM7749736" "GSM7749737" "GSM7749738" "GSM7749739"
  # h5 data
  for (i in target_gsms[target_gses == target]) {
    data <- Read10X_h5(file.path(target, i, list.files(file.path(target, i))))
    so <- CreateSeuratObject(data)
    print(paste0(target, "_", i))
    saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
  }
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE245201"
  target_gsms[target_gses == target] # "GSM7847824" "GSM7847827" "GSM7847834" "GSM7847823" "GSM7847829" "GSM7847830" "GSM7847831" "GSM7847836" "GSM7847842"
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target], features_char = "featutes")
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})



tryCatch({
  target <- "GSE222785"
  target_gsms[target_gses == target] # "GSM6932274" "GSM6932275"
  data <- readRDS(file.path(target, list.files(target)))
  cells_gsm_df <- data.frame(GSM = c("GSM6932274", "GSM6932275"),
                             cell_id = c("GH", "SI"))
  for (i in 1 : nrow(cells_gsm_df)) {
    so <- subset(data, sample == cells_gsm_df$cell_id[i])
    so <- CreateSeuratObject(so@assays$RNA@counts)
    print(paste0(target, "_", cells_gsm_df$GSM[i], "_original.rds"))
    saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", cells_gsm_df$GSM[i], "_original.rds"))
  }
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})



tryCatch({
  target <- "GSE167497"
  target_gsms[target_gses == target]
  # [1] "GSM5106144" "GSM5106146" "GSM5106147" "GSM5106149" "GSM5106151" "GSM5106153" "GSM5106155" "GSM5106157" "GSM5106159" "GSM5106161" "GSM5106163"
  # [12] "GSM5106165" "GSM5106167" "GSM5106169" "GSM5106171" "GSM5106173" "GSM5106175" "GSM5106143" "GSM5106145" "GSM5106148" "GSM5106150" "GSM5106152"
  # [23] "GSM5106154" "GSM5106156" "GSM5106158" "GSM5106160" "GSM5106162" "GSM5106164" "GSM5106166" "GSM5106168" "GSM5106170" "GSM5106172" "GSM5106174"
  # h5 data
  f <- list.files(target)
  for (i in target_gsms[target_gses == target]) {
    data <- Read10X_h5(file.path(target, f[grepl(i, f)]))
    so <- CreateSeuratObject(data)
    print(paste0(target, "_", i))
    saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
  }
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})



tryCatch({
  target <- "GSE221215"
  target_gsms[target_gses == target] # "GSM6856030" "GSM6856031" "GSM6856032" "GSM6856033" "GSM6856034" "GSM6856035" "GSM6856036" "GSM6856037" "GSM6856038" "GSM6856039" "GSM6856040"
  # h5 data
  f <- list.files(target)
  for (i in target_gsms[target_gses == target]) {
    data <- Read10X_h5(file.path(target, f[grepl(i, f)]))
    so <- CreateSeuratObject(data)
    print(paste0(target, "_", i))
    saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
  }
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})



tryCatch({
  target <- "GSE254104"
  target_gsms[target_gses == target]
  # [1] "GSM8033404" "GSM8033405" "GSM8033406" "GSM8033407" "GSM8033408" "GSM8033409" "GSM8033410"
  # [8] "GSM8033411" "GSM8033412" "GSM8386415" "GSM8386416" "GSM8386417" "GSM8386418" "GSM8386419"
  # [15] "GSM8386420" "GSM8386421" "GSM8386422" "GSM8386423" "GSM8033395" "GSM8033396" "GSM8033397"
  # [22] "GSM8033398" "GSM8033399" "GSM8033400" "GSM8033401" "GSM8033402" "GSM8033403"
  for (i in target_gsms[target_gses == target]) {
    f <- file.path(target, i)
    so <- barcodes_features_matrix(target = f, 
                                   barcodes = list.files(f)[grepl("barcodes", list.files(f))], 
                                   features = list.files(f)[grepl("features", list.files(f))], 
                                   matrix = list.files(f)[grepl("matrix", list.files(f))])
    saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
  }
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE270139"
  target_gsms[target_gses == target]
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE266033"
  target_gsms[target_gses == target]
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE261458"
  target_gsms[target_gses == target]
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE242666"
  target_gsms[target_gses == target]
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE237885"
  target_gsms[target_gses == target]
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE235193"
  target_gsms[target_gses == target]
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE233461"
  target_gsms[target_gses == target]
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE227515"
  target_gsms[target_gses == target]
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE226383"
  target_gsms[target_gses == target]
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE226382"
  target_gsms[target_gses == target]
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE226381"
  target_gsms[target_gses == target]
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE218728"
  target_gsms[target_gses == target]
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE217960"
  target_gsms[target_gses == target]
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})

tryCatch({
  target <- "GSE213446"
  target_gsms[target_gses == target] # "GSM6586233" "GSM6586235" "GSM6586237" "GSM6586239"
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})

tryCatch({
  target <- "GSE212576"
  target_gsms[target_gses == target] # "GSM6537880" "GSM6537881" "GSM6537882" "GSM6537883"
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE212351"
  target_gsms[target_gses == target] # "GSM6528450" "GSM6528451" "GSM6528452" "GSM6528453"
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})

tryCatch({
  target <- "GSE202704"
  target_gsms[target_gses == target] # "GSM6131598" "GSM6131599" "GSM6131600"
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target], features_char = "genes")
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})

tryCatch({
  target <- "GSE189626"
  target_gsms[target_gses == target] # "GSM5704972"
  for_dot_tab_data(target, gsm = target_gsms[target_gses == target], sep = " ")
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE185454"
  target_gsms[target_gses == target] # "GSM5917220" "GSM5615602" "GSM5615603"
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})

tryCatch({
  target <- "GSE181678"
  target_gsms[target_gses == target] # "GSM5509164" "GSM5509165" "GSM5509166" "GSM5509167" "GSM5509168" "GSM5509169" "GSM5509170" "GSM5509175" "GSM5509176" "GSM5509177" "GSM5509178"
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})

tryCatch({
  target <- "GSE180672"
  target_gsms[target_gses == target] # "GSM5467467" "GSM5467468" "GSM5467469" "GSM5467476" "GSM5467477" "GSM5467478"
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target], features_char = "genes")
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})

tryCatch({
  target <- "GSE179358"
  target_gsms[target_gses == target] # "GSM5416205" "GSM5416206" "GSM5416207" "GSM5416208"
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target], features_char = "genes")
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})

tryCatch({
  target <- "GSE173242"
  target_gsms[target_gses == target] # "GSM5264246" "GSM5264249" "GSM5264252" "GSM5264244" "GSM5264247" "GSM5264250"
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})

tryCatch({
  target <- "GSE166261"
  target_gsms[target_gses == target] # "GSM5067107" "GSM5067110"
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target], features_char = "genes")
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})


tryCatch({
  target <- "GSE274303"
  target_gsms[target_gses == target] # "GSM8447102"
  for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})



tryCatch({
  target <- "GSE217854"
  target_gsms[target_gses == target] # "GSM6727705" "GSM6727706" "GSM6727707" "GSM6727708" "GSM6727709" "GSM6727710" "GSM6727711"
  # h5 data
  f <- list.files(target)
  for (i in target_gsms[target_gses == target]) {
    data <- Read10X_h5(file.path(target, f[grepl(i, f)]))
    so <- CreateSeuratObject(data)
    print(paste0(target, "_", i))
    saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
  }
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})



tryCatch({
  target <- "GSE252835"
  target_gsms[target_gses == target] # "GSM8008765" "GSM8008766" "GSM8008767"
  # h5 data
  f <- list.files(target)
  for (i in target_gsms[target_gses == target]) {
    data <- Read10X_h5(file.path(target, f[grepl(i, f)]))
    so <- CreateSeuratObject(data)
    print(paste0(target, "_", i))
    saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
  }
}, error = function(e) {
  cat("Error in ", target, ":", conditionMessage(e), "\n")
})

target <- "GSE233363"
target_gsms[target_gses == target] # "GSM7426316" "GSM7426317" "GSM7426318" "GSM7426319"
for (i in target_gsms[target_gses == target]) {
  f <- file.path(target, i)
  so <- barcodes_features_matrix(target = f, 
                                 barcodes = list.files(f)[grepl("barcodes", list.files(f))], 
                                 features = list.files(f)[grepl("features", list.files(f))], 
                                 matrix = list.files(f)[grepl("matrix", list.files(f))])
  saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}

target <- "GSE248020"
target_gsms[target_gses == target] # "GSM7904795" "GSM7904794"
for (i in target_gsms[target_gses == target]) {
  data <- Read10X(file.path(target, i))
  so <- CreateSeuratObject(data)
  saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}


target <- "GSE287769"
target_gsms[target_gses == target] # "GSM8751060" "GSM8751061" "GSM8751066" "GSM8751067"
for (i in target_gsms[target_gses == target]) {
  so <- barcodes_features_matrix(target = file.path(target, i))
  saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}


target <- "GSE214733"
target_gsms[target_gses == target] # "GSM6615080"
data <- Read10X(file.path(target, "GSM6615080"))
so <- CreateSeuratObject(data)
saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_GSM6615080_original.rds"))


target <- "GSE205936"
target_gsms[target_gses == target] # "GSM6235845" "GSM6235846"
data <- fread(file.path(target, list.files(target)))

d <- t(data[, -1])
colnames(d) <- data$V1
cells_gsm_df <- data.frame(GSM = c("GSM6235845", "GSM6235846"),
                           cell_id = c("young", "old"))
for (i in 1:nrow(cells_gsm_df)) {
  so <- CreateSeuratObject(d[, grepl(cells_gsm_df$cell_id[i], colnames(d))])
  print(paste0(target, "_", cells_gsm_df$GSM[i], "_original.rds"))
  saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", cells_gsm_df$GSM[i], "_original.rds"))
}


target <- "GSE215440"
target_gsms[target_gses == target] # "GSM6637182" "GSM6637186"
data <- read.table(file.path(target, "GSE215440_metadata_oligo_12581x31.tsv"))
metadata <- subset(data, tissue == "hippocampus" & genotype == "WT")
cells_gsm_df <- data.frame(GSM = c("GSM6637182", "GSM6637186"),
                           cell_id = c("EKDL2651", "EKDL2657"))
d <- read.table(file.path(target, "GSE215440_logcounts_oligo_18833x12581.tsv"))
for (i in 1 : nrow(cells_gsm_df)) {
  so <- CreateSeuratObject(d[, data$Sample == cells_gsm_df$cell_id[i]])
  print(paste0(target, "_", cells_gsm_df$GSM[i], "_original.rds"))
  saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", cells_gsm_df$GSM[i], "_original.rds"))
}



target <- "GSE198835"
target_gsms[target_gses == target] # "GSM5957722" "GSM5957725" "GSM5957726" "GSM5957727" "GSM5957728" "GSM5957729" "GSM5957732" "GSM5957733" "GSM5957734" "GSM5957741" "GSM5957743" "GSM5957747" "GSM5957748" "GSM5957749"
data <- barcodes_features_matrix(target, barcodes = "GSE198835_Brain_barcodes.tsv", features = "GSE198835_Brain_features.tsv", matrix = "GSE198835_Brain_All_RNAcounts.mtx", 
                                 create_seurat_object = F, gene_column = 1, read_through_tsv = T, header = T)
cells <- colnames(data)
cells <- unlist(lapply(strsplit(cells, "_"), function(x) x[1]))

cells_gsm_df <- data.frame(GSM = c("GSM5957722", "GSM5957725", "GSM5957726", "GSM5957727", "GSM5957728", "GSM5957729", "GSM5957732", 
                                   "GSM5957733", "GSM5957734", "GSM5957741", "GSM5957743", "GSM5957747", "GSM5957748", "GSM5957749"),
                           cell_id = as.character(c(32, 447, 451, 453, 458, 462, 467, 468, 470, 636, 640, 69, 862, 976)))

# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi
# GSM5957722	Hippocampus, 32, H
# GSM5957725	Hippocampus, 447, H
# GSM5957726	Hippocampus, 451, H
# GSM5957727	Hippocampus, 453, H
# GSM5957728	Hippocampus, 458, H
# GSM5957729	Hippocampus, 462, H
# GSM5957732	Hippocampus, 467, H
# GSM5957733	Hippocampus, 468, H
# GSM5957734	Hippocampus, 470, H
# GSM5957741	Hippocampus, 636, H
# GSM5957743	Hippocampus, 640, H
# GSM5957747	Hippocampus, 69, H
# GSM5957748	Hippocampus, 862, H
# GSM5957749	Hippocampus, 976, H

for (i in 1 : nrow(cells_gsm_df)) {
  target_id <- cells_gsm_df$cell_id[i]
  sub_d <- data[, grepl(target_id, colnames(data))]
  so <- CreateSeuratObject(sub_d)
  print(paste0(target, "_", cells_gsm_df$GSM[i], "_original.rds"))
  saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", cells_gsm_df$GSM[i], "_original.rds"))
}





target <- "GSE164507"
target_gsms[target_gses == target] # "GSM5012427" "GSM5012428" "GSM5012429" "GSM5012431"
for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])




target <- "GSE161340"
target_gsms[target_gses == target] # "GSM4905055" "GSM4905056" "GSM4905057" "GSM4905058" "GSM4905059" "GSM4905060" "GSM4905061" "GSM4905062"
folder_read_data(target, gsm = target_gsms[target_gses == target])


target <- "GSE160512"
target_gsms[target_gses == target] # "GSM4874347" "GSM4874349" "GSM4874351" "GSM4874353" "GSM4874355" "GSM4874357" "GSM4874348" "GSM4874350" "GSM4874352" "GSM4874354" "GSM4874356" "GSM4874358"
convert_table(target, target_gsms[target_gses == target])


target <- "GSE157985"
target_gsms[target_gses == target] # "GSM4783646" "GSM4783647" "GSM4783648" "GSM4783652"

for_barcodes_features_matrix(target, gsm = target_gsms[target_gses == target])



target <- "GSE153895"
target_gsms[target_gses == target] # "GSM4658243" "GSM4658245" "GSM4658247" "GSM4658248" "GSM4658249" "GSM4658251" "GSM4658252" "GSM4658253" "GSM4658254"
convert_table(target, gsm = target_gsms[target_gses == target])



target <- "GSE150934"
target_gsms[target_gses == target] # "GSM4561523" "GSM4561524" "GSM4561525" "GSM4561526"

convert_count_table(target, files = list.files(target), gsm = c("GSM4561523", "GSM4561524", "GSM4561525", "GSM4561526"))




target <- "GSE150713"
target_gsms[target_gses == target] # "GSM4557211" "GSM4557212"

for (i in target_gsms[target_gses == target]) {
  print(i)
  f <- list.files(paste0("~/brain_blast/0_GSE_temp/", target), full.names = T)
  data <- fread(f[grepl(i, f)])
  genes <- data$V1
  data <- as.data.frame(data[, -1])
  rownames(data) <- genes
  so <- CreateSeuratObject(data)
  saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}



target <- "GSE150508"
target_gsms[target_gses == target] # "GSM4274734"

so <- barcodes_features_matrix(target, barcodes = "GSM4274734_barcodes.tsv", features = "GSM4274734_features.tsv", matrix = "GSM4274734_matrix.mtx")
saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_GSM4274734_original.rds"))


target <- "GSE150284"
target_gsms[target_gses == target] # "GSM4544743" "GSM4544744" "GSM4544745" "GSM4544746" "GSM4544747" "GSM4544748" "GSM4544749" "GSM4544750"

files <- c("GSE150284_Native_counttable.txt", "GSE150284_Converted_counttable.txt")

convert_count_table(target, files, gsm = c("GSM4544743", "GSM4544744", "GSM4544745", "GSM4544746", "GSM4544747", "GSM4544748", "GSM4544749", "GSM4544750"))



target <- "GSE143796"
target_gsms[target_gses == target] # "GSM4551552" "GSM4551553"

for (i in target_gsms[target_gses == target]) {
  print(i)
  f <- list.files(paste0("~/brain_blast/0_GSE_temp/", target))
  so <- barcodes_features_matrix(target, 
                                 barcodes = f[grepl(i, f) & grepl("barcodes", f)], 
                                 features = f[grepl(i, f) & grepl("features", f)], 
                                 matrix = f[grepl(i, f) & grepl("matrix", f)])
  saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}


target <- "GSE140793"
target_gsms[target_gses == target] # "GSM4185170" "GSM4185171" "GSM4185172" "GSM4185173"

for (i in target_gsms[target_gses == target]) {
  print(i)
  f <- list.files(paste0("~/brain_blast/0_GSE_temp/", target))
  data <- read.delim(paste0("~/brain_blast/0_GSE_temp/GSE140793/", f[grepl(i, f)]), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  so <- CreateSeuratObject(data)
  saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
}



target <- "GSE133018"
target_gsms[target_gses == target] # "GSM3898392"

so <- barcodes_features_matrix(target, barcodes = "barcodes.tsv", features = "genes.tsv", matrix = "matrix.mtx")
saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_GSM3898392_original.rds"))




#######################
# "GSE130653"
target <- "GSE130653"
target_gsms[target_gses == target]
# "GSM3746421" "GSM3746422" "GSM3746425" "GSM3746426"

d <- read.table(file.path(target, "GSE130653_D1Tom_UMI_count_table.txt"))
id <- colnames(d)
id <- unlist(lapply(strsplit(id, "_"), function(x) paste0(x[1], "_", x[2])))
unique(id)

# unknown GSM ID 😠


#######################
# "GSE165440"
target <- "GSE165440"
target_gsms[target_gses == target]
# "GSM5033670"

d <- read.csv(file.path(target, "GSM5033670_WT_all_UMI.csv"), row.names = 1)
s <- CreateSeuratObject(d)
s$orig.ident <- "GSM5033670"

setwd("~/brain_blast/All_seurat_object")
saveRDS(s, paste0(target, "_GSM5033670_original.rds"))



#######################
# "GSE233763"
# "GSM7434367" "GSM7434368" "GSM7434370" "GSM7434373" "GSM7434374" "GSM7434375" "GSM7434376" "GSM7434377"

# check if the GSE data is already downloaded 
setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
"GSE233763" %in% gse_files

gsm_files <- list.files("GSE233763")

csv <- read.csv("GSE233763/GSE233763_meta_CIE_data.csv")
csv %>% group_by(animal) %>% summarise(x = unique(group))


so <- create_seurat_object("GSE233763", "GSE233763_barcodes.tsv", "GSE233763_features.tsv", "GSE233763_matrix.mtx", "GSE233763")
so$project <- csv$animal
so <- so[, csv$group == "control"]
so$project <- c("GSM7434367", "GSM7434368", "GSM7434370", "GSM7434373", "GSM7434374", "GSM7434375", "GSM7434376", "GSM7434377")[match(so$project, unique(so$project))]

so$orig.ident <- so$project
so$project <- NULL

# save seurat object separately

setwd("~/brain_blast/All_seurat_object")
for (i in unique(so$orig.ident)) {
  subs <- so[, so$orig.ident == i]
  saveRDS(subs, paste0("GSE233763","_", i, "_original.rds"))
  print(i)
}


#######################
gse <- "GSE202579" 
# "GSM6124717" "GSM6124719"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)

csv <- read.csv(file.path(gse, "GSE202579_Metadata_allctypes_WTLibs.csv"))
mtx <- read.table(file.path(gse, "GSE202579_10X_WT.FACS_allctype_rawcounts.tsv"))

so <- CreateSeuratObject(counts = mtx, project = gse)
so$project <- csv$Library
so <- subset(so, project %in% c("FACS_1st_GM", "FACS_2nd_GM"))

so$project <- c("GSM6124717", "GSM6124719")[match(so$project, unique(so$project))]

so$orig.ident <- so$project
so$project <- NULL

setwd("~/brain_blast/All_seurat_object")
for (i in unique(so$orig.ident)) {
  subs <- so[, so$orig.ident == i]
  saveRDS(subs, paste0(gse,"_", i, "_original.rds"))
  print(i)
}


#######################
gse <- "GSE137665"
# "GSM4083916"

### undistinguishable GSM ID

# target_df$GSM[target_df$GSE == gse]
# 
# setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
# gse_files <- list.files()
# gse %in% gse_files
# 
# gsm_files <- list.files(gse)
# gsm_files
# 
# m <- read.table(file.path(gse, "GSE137665_exp_matrix.all.tsv"), sep = "\t", header = T, row.names = 1)
# b <- colnames(m)
# b <- unlist(lapply(strsplit(b, "\\."), function(x) x[2]))


#######################
gse <- "GSE130708"
# "GSM3748087" "GSM3748089"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

mtx <- read.table(file.path(gse, "GSM3748087_190c.isoforms.matrix.txt"), header = T)
gen <- mtx[, 1]
m <- mtx[, -1:-2]
for (i in unique(gen)) {
  if (sum(mtx$geneId == i) == 1) {
  } else {
    m[which(gen == i)[1], ] <- apply(m[which(gen == i), ], 2, sum)
  }
}
m <- m[!duplicated(gen), ]
rownames(m) <- gen[!duplicated(gen)]

so <- CreateSeuratObject(m, project = "GSM3748087")

setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse, "_", "GSM3748087_original.rds"))



setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

mtx <- read.table(file.path(gse, "GSM3748089_951c.isoforms.matrix.txt"), header = T)
gen <- mtx[, 1]
m <- mtx[, -1:-2]
for (i in unique(gen)) {
  if (sum(mtx$geneId == i) == 1) {
  } else {
    m[which(gen == i)[1], ] <- apply(m[which(gen == i), ], 2, sum)
  }
}
m <- m[!duplicated(gen), ]
rownames(m) <- gen[!duplicated(gen)]

so <- CreateSeuratObject(m, project = "GSM3748089")

setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse, "_", "GSM3748089_original.rds"))




#######################
gse <- "GSE237915"
# "GSM7656310" "GSM7656311"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

so <- create_seurat_object(gse, "GSM7656310_Healthy__replicate1_barcodes.tsv", "GSM7656310_Healthy__replicate1_features.tsv", "GSM7656310_Healthy__replicate1_matrix.mtx", "GSM7656310")
setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse, "_", "GSM7656310_original.rds"))
so@assays$RNA$counts[1:3,1:3]


### in GSM7656311, .mtx cannot be read by readMM()
# setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
# so <- create_seurat_object(gse, "GSM7656311_Healthy__replicate2_barcodes.tsv", "GSM7656311_Healthy__replicate2_features.tsv", "GSM7656311_Healthy__replicate2_matrix.mtx", "GSM7656311")
# setwd("~/brain_blast/All_seurat_object")
# saveRDS(so, paste0(gse, "_", "GSM7656311_original.rds"))


#######################
gse <- "GSE224686"
# "GSM7029483" "GSM7029484" "GSM7029487" "GSM7029488" "GSM7029491" "GSM7029492"

### in all GSM, cells' GSM is indistinguishable

# target_df$GSM[target_df$GSE == gse]
# 
# setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
# gse_files <- list.files()
# gse %in% gse_files
# 
# gsm_files <- list.files(gse)
# gsm_files
# 
# so <- create_seurat_object(gse, "GSE224686_barcodes.tsv", "GSE224686_features.tsv", "GSE224686_matrix.mtx", gse)
# so@assays$RNA$counts[1:3,1:3]


#######################
gse <- "GSE247594"
# "GSM7893463" "GSM7893464" "GSM7893465" "GSM7893466" "GSM7893467" "GSM7893479" "GSM7893480" "GSM7893481"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
so <- Read10X_h5(file.path(gse, "GSM7893481_M1M2_RFP_B_filtered.h5"))
so <- CreateSeuratObject(so, project = "GSM7893481")
setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse, "_", "GSM7893481_original.rds"))

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
so <- Read10X_h5(file.path(gse, "GSM7893480_M1M2_GFP_B_filtered.h5"))
so <- CreateSeuratObject(so, project = "GSM7893480")
setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse, "_", "GSM7893480_original.rds"))

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
so <- Read10X_h5(file.path(gse, "GSM7893479_S2_B_filtered.h5"))
so <- CreateSeuratObject(so, project = "GSM7893479")
setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse, "_", "GSM7893479_original.rds"))

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
so <- Read10X_h5(file.path(gse, "GSM7893467_M1M2_RFP_A_filtered.h5"))
so <- CreateSeuratObject(so, project = "GSM7893467")
setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse, "_", "GSM7893467_original.rds"))

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
so <- Read10X_h5(file.path(gse, "GSM7893466_M1M2_GFP_A_filtered.h5"))
so <- CreateSeuratObject(so, project = "GSM7893466")
setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse, "_", "GSM7893466_original.rds"))

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
so <- Read10X_h5(file.path(gse, "GSM7893465_M1M2_RFP_clogged_A_filtered.h5"))
so <- CreateSeuratObject(so, project = "GSM7893465")
setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse, "_", "GSM7893465_original.rds"))

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
so <- Read10X_h5(file.path(gse, "GSM7893464_M1M2_GFP_clogged_A_filtered.h5"))
so <- CreateSeuratObject(so, project = "GSM7893464")
setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse, "_", "GSM7893464_original.rds"))

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
so <- Read10X_h5(file.path(gse, "GSM7893463_S2_output_filtered.h5"))
so <- CreateSeuratObject(so, project = "GSM7893463")
setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse, "_", "GSM7893463_original.rds"))


#######################
gse <- "GSE206330" 
# "GSM6251277" "GSM6251279" "GSM6251281" "GSM6251283"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

m <- read.table(file.path(gse, "GSE206330_processed_SoupX_corrected.txt"))
c <- colnames(m)
b <- read.csv(file.path(gse, "GSE206330_processed_SoupX_corrected_metadata.csv"))

so <- CreateSeuratObject(m, project = gse)
so$orig.ident <- b$Sample
so <- subset(so, orig.ident %in% c("1M_CTRL", "2M_CTRL", "3M_CTRL", "4M_CTRL"))
so$orig.ident <- c("GSM6251277", "GSM6251279", "GSM6251281", "GSM6251283")[match(so$orig.ident, unique(so$orig.ident))]

setwd("~/brain_blast/All_seurat_object")
for (i in unique(so$orig.ident)) {
  subs <- so[, so$orig.ident == i]
  saveRDS(subs, paste0(gse,"_", i, "_original.rds"))
  print(i)
}


#######################
gse <- "GSE171326"
# "GSM5223073" "GSM5223074" "GSM5223075" "GSM5223076"

### in all GSM, cells' GSM is indistinguishable

# target_df$GSM[target_df$GSE == gse]
# 
# setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
# gse_files <- list.files()
# gse %in% gse_files
# 
# gsm_files <- list.files(gse)
# gsm_files
# 
# m <- read.table(file.path(gse, "GSE171326_mouse_single_cell_raw_cell_x_gene.tsv"), sep = "\t")
# b <- read.table(file.path(gse, "GSE171326_mouse_single_cell_metadata.tsv"), sep = "\t")
# 
# so <- CreateSeuratObject(m, project = gse)
# so$orig.ident <- b$condition
# so <- subset(so, orig.ident == "WT")


#######################
gse <- "GSE209573"
# "GSM6377031"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

m <- read.csv(file.path(gse, "GSM6377031_Brain_EC_normalized_expression_matrix.csv"))
rownames(m) <- m$X
m <- m[, -1]
so <- CreateSeuratObject(m, project = 'GSM6377031')

setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse,"_GSM6377031_original.rds"))


#######################
gse <- "GSE209574" 
# "GSM6377034"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

m <- read.csv(file.path(gse, "GSM6377034_Brain_MHCII_normalized_expression_matrix.csv"), row.names = 1)
so <- CreateSeuratObject(m, project = 'GSM6377034')
setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse,"_GSM6377034_original.rds"))


#######################
gse <- "GSE158096"
# [1] "GSM4792185" "GSM4792186" "GSM4792190" "GSM4792191" "GSM4792192" "GSM4792193" "GSM4792194" "GSM4792195"
# [9] "GSM5808124" "GSM5808125" "GSM5808126" "GSM5808128" "GSM5808129" "GSM5808133" "GSM5808134" "GSM5808135"
# [17] "GSM5808136" "GSM5808137" "GSM5808138" "GSM5808127"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

m <- read.table(file.path(gse, "GSE158096_scRNA_Cx3cr1_GFP_P60_raw_counts.dge.txt"))
b <- read.table(file.path(gse, "GSE158096_scRNA_Cx3cr1_GFP_P60_metadata.txt"), row.names = 1, header = T, sep = "\t")

so <- CreateSeuratObject(m, project = "GSE158096")
so$orig.ident <- b$dataset

so$orig.ident <- c("GSM5808124", "GSM5808127", "GSM5808125", "GSM5808128", "GSM5808126", "GSM5808129")[
  match(so$orig.ident, unique(so$orig.ident))
]

setwd("~/brain_blast/All_seurat_object")
for (i in unique(so$orig.ident)) {
  subs <- so[, so$orig.ident == i]
  saveRDS(subs, paste0(gse,"_", i, "_original.rds"))
  print(i)
}


setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")

m <- read.table(file.path(gse, "GSE158096_scRNA_Cx3cr1_GFP_raw_counts.dge.txt"))
b <- read.table(file.path(gse, "GSE158096_scRNA_Cx3cr1_GFP_metadata.txt"), row.names = 1, header = T, sep = "\t")

so <- CreateSeuratObject(m, project = "GSE158096")
so$orig.ident <- paste(b$Replicate, b$Layer)

so$orig.ident <- c("GSM4792192", "GSM4792195", "GSM4792191", "GSM4792194", "GSM4792190", "GSM4792193")[
  match(so$orig.ident, unique(so$orig.ident))
]

setwd("~/brain_blast/All_seurat_object")
for (i in unique(so$orig.ident)) {
  subs <- so[, so$orig.ident == i]
  saveRDS(subs, paste0(gse,"_", i, "_original.rds"))
  print(i)
}


setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")

m <- read.table(file.path(gse, "GSE158096_scRNA_Fezf2_Control_KO_raw_counts.dge.txt"))
b <- read.table(file.path(gse, "GSE158096_scRNA_Fezf2_Control_KO_metadata.txt"), row.names = 1, header = T, sep = "\t")

so <- CreateSeuratObject(m, project = "GSE158096")
so$orig.ident <- b$dataset
so <- subset(so, orig.ident %in% c("P14_Fezf2_WT_L1-4_rep2", "P14_Fezf2_WT_L5_rep2", "P14_Fezf2_WT_L6_rep2",
                                   "P14_Fezf2_WT_L1-4_rep3", "P14_Fezf2_WT_L5_rep3", "P14_Fezf2_WT_L6_rep3"))

so$orig.ident <- c("GSM5808135", "GSM5808134", "GSM5808133", "GSM5808138", "GSM5808137", "GSM5808136")[
  match(so$orig.ident, unique(so$orig.ident))
]

setwd("~/brain_blast/All_seurat_object")
for (i in unique(so$orig.ident)) {
  subs <- so[, so$orig.ident == i]
  saveRDS(subs, paste0(gse,"_", i, "_original.rds"))
  print(i)
}



setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")

m <- read.table(file.path(gse, "GSE158096_snRNA_Fezf2WTKO_raw_counts.dge.txt"))
b <- read.table(file.path(gse, "GSE158096_snRNA_Fezf2WTKO_metadata.txt"), row.names = 1, header = T, sep = "\t")

so <- CreateSeuratObject(m, project = "GSE158096")
so$orig.ident <- b$dataset
so <- subset(so, orig.ident == "WT")

so$orig.ident <- unlist(lapply(strsplit(rownames(b), "_"), function(x) x[2]))

so$orig.ident <- c("GSM4792185", "GSM4792186")[
  match(so$orig.ident, unique(so$orig.ident))
]

setwd("~/brain_blast/All_seurat_object")
for (i in unique(so$orig.ident)) {
  subs <- so[, so$orig.ident == i]
  saveRDS(subs, paste0(gse,"_", i, "_original.rds"))
  print(i)
}



#######################
gse <- "GSE190940"
# [1] "GSM5754061" "GSM5754062" "GSM5754063" "GSM5754064" "GSM5754065" "GSM5754066" "GSM5754067" "GSM5754068"
# [9] "GSM5754069" "GSM5754070" "GSM5754071" "GSM5754072" "GSM5754073" "GSM5754074" "GSM5754075" "GSM5754076"
# [17] "GSM5754077" "GSM5754078" "GSM5754079" "GSM5754080" "GSM5754081" "GSM5754082" "GSM5754083"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

df <- data.frame(GSM = target_df$GSM[target_df$GSE == gse],
                 P = c(rep(c(8, 14, 17, 21, 28), each = 4), rep(38, 3)),
                 rep = c(rep(c("1a", "1b", "2a", "2b"), 5), c("1a", "2a", "2b")))


for (k in c(8, 14, 17, 21, 28, 38)) {
  setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
  id <- gsm_files[grepl(paste0("P", k, "NR"), gsm_files)]
  
  m <- read.csv(file.path(gse, id), row.names = 1, header = T)
  print(k)
  
  b <- colnames(m)
  
  if ("Xkr4" %in% b) {
    m <- t(m)
    b <- colnames(m)
  }
  
  r <- unlist(lapply(strsplit(b, "_"), function(x) x[2]))
  
  so <- CreateSeuratObject(m, project = gse)
  so$orig.ident <- r
  
  tg <- df$GSM[df$P == k]
  tid <- paste0(df$rep[df$P == k], "-P", k)
  
  so$orig.ident <- tg[match(so$orig.ident, tid)]
  
  setwd("~/brain_blast/All_seurat_object")
  for (i in unique(so$orig.ident)) {
    subs <- so[, so$orig.ident == i]
    saveRDS(subs, paste0(gse,"_", i, "_original.rds"))
    print(i)
  }
}




#######################
gse <- "GSE127449"
# "GSM3634414" "GSM3634415" "GSM3634416" "GSM3634417"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

so <- create_seurat_object(gse, "GSE127449_microglia.barcode.tsv", "GSE127449_microglia.genes.tsv", "GSE127449_microglia.matrix.mtx", gse)
b <- colnames(so)
b <- unlist(lapply(strsplit(b, "\\."), function(x) x[1]))

so$orig.ident <- b
so <- subset(so, orig.ident %in% c("ctx0323_p9", "ctx0323_p28", "ctx0323_p9_2", "ctx0323_p28_2"))

so$orig.ident <- c("GSM3634414", "GSM3634416", "GSM3634415", "GSM3634417")[
  match(so$orig.ident, unique(so$orig.ident))
]

setwd("~/brain_blast/All_seurat_object")
for (i in unique(so$orig.ident)) {
  subs <- so[, so$orig.ident == i]
  saveRDS(subs, paste0(gse,"_", i, "_original.rds"))
  print(i)
}



#######################
gse <- "GSE176350" 
# "GSM5363097"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

so <- create_seurat_object(gse, "GSM5363097_P3_barcodes.tsv", "GSM5363097_P3_features.tsv", "GSM5363097_P3_matrix.tsv", gse)
so$orig.ident <- "GSM5363097"

setwd("~/brain_blast/All_seurat_object")
for (i in unique(so$orig.ident)) {
  subs <- so[, so$orig.ident == i]
  saveRDS(subs, paste0(gse,"_", i, "_original.rds"))
  print(i)
}


#######################
gse <- "GSE147261"
# "GSM4422853" "GSM4422854"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

so <- Read10X(file.path(gse, "GSM4422853"))
so <- CreateSeuratObject(so, project = "GSM4422853")

setwd("~/brain_blast/All_seurat_object")
saveRDS(subs, paste0(gse,"_GSM4422853_original.rds"))


setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
so <- Read10X(file.path(gse, "GSM4422854"))
so <- CreateSeuratObject(so, project = "GSM4422854")

setwd("~/brain_blast/All_seurat_object")
saveRDS(subs, paste0(gse,"_GSM4422854_original.rds"))



#######################
gse <- "GSE211534"
# "GSM6475204" "GSM6475205" "GSM6475206" "GSM6475207" "GSM6475208" "GSM6475209"
# "GSM6475208" is not available...

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files


for (k in target_df$GSM[target_df$GSE == gse]) {
  print(k)
  setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
  id <- gsm_files[grepl(k, gsm_files)]
  
  for (i in id) {
    m <- read.csv(file.path(gse, i), row.names = 1)
    if (i == id[1]) {
      so <- m
    } else {
      so <- cbind(so, m)
    }
  }
  
  so <- CreateSeuratObject(so, project = gse)
  so$orig.ident <- k
  
  setwd("~/brain_blast/All_seurat_object")
  saveRDS(so, paste0(gse,"_", k, "_original.rds"))
}



#######################
gse <- "GSE214337"
# "GSM6604364"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

so <- create_seurat_object(gse, 
                           "GSM6604364_AAV-SIK3-WT_barcodes.tsv",
                           "GSM6604364_AAV-SIK3-WT_features.tsv",
                           "GSM6604364_AAV-SIK3-WT_matrix.mtx", "GSM6604364")

setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse,"_GSM6604364_original.rds"))


#######################
gse <- "GSE198640"
# "GSM5954173" "GSM5954174" "GSM5954175" "GSM5954176"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

so <- Read10X_h5(file.path(gse, "GSE198640_CLOCKSEQ_COUNTS_FILTERED_P56_WT.h5ad"))
so <- CreateSeuratObject(so, project = gse)

b <- colnames(so)
b <- unlist(lapply(strsplit(b, "_"), function(x) paste(c(x[1], x[2], x[3], x[4]), collapse = "_")))

so$orig.ident <- b
so$orig.ident <- c("GSM5954173", "GSM5954174", "GSM5954175", "GSM5954176")[
  match(so$orig.ident, unique(so$orig.ident))
]

setwd("~/brain_blast/All_seurat_object")
for (i in unique(so$orig.ident)) {
  subs <- so[, so$orig.ident == i]
  saveRDS(subs, paste0(gse,"_", i, "_original.rds"))
  print(i)
}


#######################
gse <- "GSE234052"
# "GSM7442823" "GSM7442826" "GSM7442828"
# why there are more than 40,000,000 cell barcodes with empty gene counts
# it makes data just heavy and process very slow 😡😡😡

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

b <- read.table(file.path(gse, "GSE234052_barcodes.tsv"), sep = "\t")
f <- read.table(file.path(gse, "GSE234052_features.tsv"), sep = "\t")
m <- readMM(file.path(gse, "GSE234052_matrix.mtx"))

id <- unlist(lapply(strsplit(b$V1, "-"), function(x) x[2]))

rownames(m) <- as.character(1:nrow(m)) # as gene name is overlapping
colnames(m) <- b$V1

so <- CreateSeuratObject(m, project = gse, min.features = 200)
b <- colnames(so)
id <- unlist(lapply(strsplit(b, "-"), function(x) x[2]))

m <- so@assays$RNA@counts
rownames(m) <- f$V2

so <- CreateSeuratObject(m, project = gse)

so$orig.ident <- id
so <- subset(so, orig.ident %in% c(1, 3, 5))
so$orig.ident <- c("GSM7442823", "GSM7442826", "GSM7442828")[
  match(so$orig.ident, unique(so$orig.ident))
]

setwd("~/brain_blast/All_seurat_object")
for (i in unique(so$orig.ident)) {
  subs <- so[, so$orig.ident == i]
  saveRDS(subs, paste0(gse,"_", i, "_original.rds"))
  print(i)
}


#######################
gse <- "GSE240687"
# "GSM7707556" "GSM7707557" "GSM7707558" "GSM7707559" "GSM7707560" "GSM7707561" "GSM7707562" "GSM7707563"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files


for (k in target_df$GSM[target_df$GSE == gse]) {
  print(k)
  setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
  id <- gsm_files[grepl(k, gsm_files)]
  so <- create_seurat_object(gse, id[1], id[2], id[3], k)
  
  so$orig.ident <- k
  
  setwd("~/brain_blast/All_seurat_object")
  saveRDS(so, paste0(gse,"_", k, "_original.rds"))
}

#######################
gse <- "GSE189907"
# "GSM5709412"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files

so <- Read10X_h5(file.path(gse, "GSM5709412_v1_raw_feature_bc_matrix.h5"))
so <- CreateSeuratObject(so, project = "GSM5709412")

so <- subset(so, nCount_RNA > 200)

setwd("~/brain_blast/All_seurat_object")
saveRDS(so, paste0(gse,"_GSM5709412_original.rds"))


#######################
gse <- "GSE180294"
# [1] "GSM5460325" "GSM5460327" "GSM5460329" "GSM5460330" "GSM5460333" "GSM5460334"

target_df$GSM[target_df$GSE == gse]

setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
gse_files <- list.files()
gse %in% gse_files

gsm_files <- list.files(gse)
gsm_files


for (k in target_df$GSM[target_df$GSE == gse]) {
  print(k)
  setwd("~/brain_blast/paper_scraping/10x_mouse_cortex/original_data")
  id <- gsm_files[grepl(k, gsm_files)]
  m <- read.csv(file.path(gse, id), row.names = 1)
  
  so <- CreateSeuratObject(m, project = k)
  
  setwd("~/brain_blast/All_seurat_object")
  saveRDS(so, paste0(gse,"_", k, "_original.rds"))
}

