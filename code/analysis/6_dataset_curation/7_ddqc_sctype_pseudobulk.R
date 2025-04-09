
###############################


## use hway/sc_igaku2 image!!!


###############################

library(Seurat)
library(openxlsx)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggforce)

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "6_dataset_curation"
STEP <- 7


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

# load gene set preparation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R")
# load cell type annotation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")


####################### perform DDQC and ScType repeatedly

setwd("~/Projects/Brain_Blast")
d <- read.csv(paste0("data/metadata/1_dataset_curation/0_10X_mouse_cortex.csv"))
target_GSE <- read.csv(paste0("data/metadata/", sub.project, "/0_250404_hipp_AD_WT.csv"))
m <- subset(target_GSE, generalized_model %in% c("WT", "AD"))

# retrieve data of WT or AD in which mice weeks old is between 7 and 60
setwd("~/brain_blast/All_seurat_object") # check existed GSM
f1 <- list.files()
gsm1 <- unlist(lapply(strsplit(f1, "_"), function(x) x[2]))


# set data output directory
original.seurat.object.path <- "~/brain_blast/All_seurat_object"
annotated.all.path <- "~/brain_blast/All_annotated"
annotated.MG.path <- "~/brain_blast/All_microglia"
annotated.Ast.path <- "~/brain_blast/All_astrocyte"
annotated.Olg.path <- "~/brain_blast/All_oligodendrocyte"



# check which Seurat object has not annotated
setwd(annotated.all.path) # check already converted GSM
f2 <- list.files()
gsm2 <- unlist(lapply(strsplit(f2, "_"), function(x) x[2]))

target.files <- f1[!(gsm1 %in% gsm2) & (gsm1 %in% m$GSM)]


for (i in target.files) {
  tryCatch({
    setwd(original.seurat.object.path)
    d <- readRDS(i)
    
    if (d@version == "5.0.1") {
      d[["RNA"]] <- as(object = d[["RNA"]], Class = "Assay")
    }
    
    d <- subset(d, nFeature_RNA > 0)
    
    # process only datasets that exceed the dimension of PCA
    if (ncol(d) > 50) {
      gsm <- strsplit(i, "_")[[1]][2]
      gse <- strsplit(i, "_")[[1]][1]
      
      d$GSM <- gsm
      d$GSE <- gse
      d$sex <- m$sex[m$GSM == gsm]
      d$age <- as.numeric(m$weeks_old[m$GSM == gsm])
      
      d$genotype <- m$generalized_genotype[m$GSM == gsm]
      d$model <- m$generalized_model[m$GSM == gsm]
      d$scsn <- m$cell_or_nuclei[m$GSM == gsm]
      
      
      d <- DDQC.ScType(d, SNN.resolution = 1, annotation = "Before_DDQC_",
                       database.path = "~/Projects/Brain_Blast/data/metadata/2_semi_automated_celltype_annotation/0_ScTypeDB_mouse_v3.xlsx")
      d <- DDQC.ScType(d, SNN.resolution = 1, run.DDQC = F, annotation = "After_DDQC_",
                       database.path = "~/Projects/Brain_Blast/data/metadata/2_semi_automated_celltype_annotation/0_ScTypeDB_mouse_v3.xlsx")
      name <- gsub("original.rds", "ScType.rds", i)
      
      setwd(annotated.all.path)
      saveRDS(d, name)
      
      image <- d@images
      d@images <- list()
      
      # for microglia
      if ("Microglial cells" %in% unique(d$After_DDQC_Brain)) {
        mg <- subset(d, After_DDQC_Brain == "Microglial cells")
        if (ncol(mg) > 30) {
          print("microglia")
          mg <- DDQC.ScType(mg, SNN.resolution = 1, run.DDQC = F, annotation = "GreenGS_",
                            database.path = "~/Projects/Brain_Blast/data/metadata/2_semi_automated_celltype_annotation/0_ScTypeDB_mouse_v3.xlsx",  
                            database = "Microglial cells", source_db = "GreenGS.2024")
          setwd(annotated.MG.path)
          name <- gsub("original.rds", "microglia.rds", i)
          saveRDS(mg, name)
        }
      }
      
      # for astrocyte
      if ("Astrocytes" %in% unique(d$After_DDQC_Brain)) {
        mg <- subset(d, After_DDQC_Brain == "Astrocytes")
        if (ncol(mg) > 30) {
          print("astrocyte")
          mg <- DDQC.ScType(mg, SNN.resolution = 1, run.DDQC = F, annotation = "GreenGS_",
                            database.path = "~/Projects/Brain_Blast/data/metadata/2_semi_automated_celltype_annotation/0_ScTypeDB_mouse_v3.xlsx",  
                            database = "Astrocytes", source_db = "GreenGS.2024")
          setwd(annotated.Ast.path)
          name <- gsub("original.rds", "astrocyte.rds", i)
          saveRDS(mg, name)
        }
      }
      
      # for oligodendrocyte
      if ("Oligodendrocytes" %in% unique(d$After_DDQC_Brain)) {
        mg <- subset(d, After_DDQC_Brain == "Oligodendrocytes")
        if (ncol(mg) > 30) {
          print("oligodendrocyte")
          mg <- DDQC.ScType(mg, SNN.resolution = 1, run.DDQC = F, annotation = "GreenGS_",
                            database.path = "~/Projects/Brain_Blast/data/metadata/2_semi_automated_celltype_annotation/0_ScTypeDB_mouse_v3.xlsx",  
                            database = "Oligodendrocytes", source_db = "GreenGS.2024")
          setwd(annotated.Olg.path)
          name <- gsub("original.rds", "oligodendrocyte.rds", i)
          saveRDS(mg, name)
        }
      }
      
      print(paste0(i, ": done"))
    }
  }, error = function(e) {
    message(paste0("Error in file ", i, ": ", conditionMessage(e)))
  })
}



####################### create pseudobulk repeatedly

setwd("~/Projects/Brain_Blast")

sctype.annotated.all.path <- "~/brain_blast/All_annotated"
f <- list.files(sctype.annotated.all.path)
target_GSE <- read.csv(paste0("data/metadata/", sub.project, "/0_250404_hipp_AD_WT.csv"))
metadata <- subset(target_GSE, generalized_model %in% c("WT", "AD"))
gsm <- unlist(lapply(strsplit(f, "_"), function(x) x[2]))

target.files <- f[gsm %in% metadata$GSM]

pseudobulk.list <- list()
metalist1 <- list()
metalist2 <- list()
metalist3 <- list()

MG.path <- "~/brain_blast/All_microglia"
Ast.path <- "~/brain_blast/All_astrocyte"
Olg.path <- "~/brain_blast/All_oligodendrocyte"


target.cells <- c("Astrocytes", "Microglial cells", "Oligodendrocyte precursor cells",
                  "Oligodendrocytes", "Endothelial cells", "GABAergic neurons", "Glutamatergic neurons")

target_genes <- read.csv(paste0("data/metadata/0_reference_genes.csv"))
target_genes <- unique(target_genes$x)

gsms <- unlist(lapply(strsplit(target.files, "_"), function(x) x[2]))


for (file in target.files[!(gsms %in% names(metalist1))]) {
  cat("import data... ")
  
  d <- readRDS(file.path(sctype.annotated.all.path, file))
  m <- d@meta.data
  
  # celltype-wise RNA count meta information
  m <- subset(m, After_DDQC_Brain %in% target.cells)
  
  if (nrow(m) > 1) {
    # summarize metadata
    m <- summarize_metadata(m, metadata)
    metalist1[[unique(m$GSM)]] <- m
    
    # glial cluster-wise sctype-score
    sctype.score <- summarize_sctype_score(d)
    metalist2[[unique(m$GSM)]] <- sctype.score
    
    # create median pseudobulk and its marker gene expression
    pseudo.list <- create_glial_median_pseudobulk_count_list(d, target.cells, target_genes)
    
    metalist3[[unique(m$GSM)]] <- pseudo.list$paseudpobulk_marker_gene
    pseudobulk.list[[unique(m$GSM)]] <- pseudo.list$pseudobulk_all_gene
  }
  cat(file, "\n")
}


meta1 <- do.call(rbind, metalist1)
meta3 <- do.call(rbind, metalist3)

write.csv(meta1, paste0("data/figure_data/", sub.project, "/", STEP, "_celltype_RNA_count_meta_information.csv"), row.names = F)
write.csv(meta3, paste0("data/figure_data/", sub.project, "/", STEP, "_pseudocount_marker_genes.csv"), row.names = F)


saveRDS(metalist2, paste0("data/processed_data/", sub.project, "/", STEP, "_celltype_median_sctype_score.rds"))
saveRDS(pseudobulk.list, paste0("data/processed_data/", sub.project, "/", STEP, "_all_celltype_median_count.rds"))


m <- readRDS(paste0("data/processed_data/", sub.project, "/", STEP, "_celltype_median_sctype_score.rds"))
m <- lapply(m, function(x) {
  x <- x[rownames(x) %in% target.cells, colnames(x) %in% target.cells, drop = F]
  data.frame(ScType_score = matrix(x, ncol = 1),
             Cell = rep(rownames(x), ncol(x)),
             Celltype = rep(colnames(x), each = nrow(x)))
})
df <- cbind(do.call(rbind, m))
df$GSM <- rep(names(m), unlist(lapply(m, nrow)))


write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_celltype_median_sctype_score.csv"), row.names = F)


