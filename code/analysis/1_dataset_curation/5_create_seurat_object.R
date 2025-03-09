library(dplyr)
library(Seurat)
library(Matrix)

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"
STEP <- 5


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

d <- read.csv(paste0("data/metadata/", sub.project, "/0_10X_mouse_cortex.csv"))


# check which GSM is already converted to seurat objects
setwd("~/brain_blast/All_seurat_object")
file <- list.files()
gsms <- unlist(lapply(strsplit(file, "_"), function(x) x[2]))


# obtain GSM of WT and AD which has not been converted
d <- subset(d, generalized_model %in% c("WT", "AD"))
target_df <- d[!(d$GSM %in% gsms), ]
target_gsms <- target_df$GSM
target_gses <- target_df$GSE
#  [1] "GSE233763" "GSE180294" "GSE202579" "GSE137665" "GSE130708" "GSE237915" "GSE224686" "GSE247594" "GSE206330" "GSE171326"
# [11] "GSE214337" "GSE211534" "GSE215440" "GSE209573" "GSE209574" "GSE158096" "GSE190940" "GSE127449" "GSE176350" "GSE147261"
# [21] "GSE198640" "GSE234052" "GSE240687" "GSE189907" "GSE165440" "GSE130653"

setwd("~/brain_blast/All_GSE")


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

