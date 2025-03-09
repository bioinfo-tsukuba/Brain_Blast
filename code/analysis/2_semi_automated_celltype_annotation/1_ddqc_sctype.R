library(Seurat)
library(openxlsx)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggforce)

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "2_semi_automated_celltype_annotation"
STEP <- 1


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

# load gene set preparation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R")
# load cell type annotation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")

options(Seurat.object.assay.version = "v4")


########################### example data for sanity check

setwd("~/brain_blast/All_seurat_object") # check existed GSM
f <- file <- "GSE175546_GSM5341444_original.rds"

d <- readRDS(f)

if (d@version == "5.0.1") {
  d[["RNA"]] <- as(object = d[["RNA"]], Class = "Assay")
}

d <- subset(d, nFeature_RNA > 0)

d <- DDQC.ScType(d, SNN.resolution = 1, annotation = "Before_DDQC_",
                 database.path = file.path("data/metadata", sub.project, "0_ScTypeDB_mouse_v3.xlsx"))

saveRDS(d, paste0("data/figure_data/", sub.project, "/", STEP, "_GSE175546_GSM5341444_Before_DDQC.rds"))


d <- DDQC.ScType(d, SNN.resolution = 1, run.DDQC = F, annotation = "After_DDQC_",
                 database.path = file.path("data/metadata", sub.project, "0_ScTypeDB_mouse_v3.xlsx"))

saveRDS(d, paste0("data/figure_data/", sub.project, "/", STEP, "_GSE175546_GSM5341444_After_DDQC.rds"))



####################### perform DDQC and ScType repeatedly

d <- read.csv(paste0("data/metadata/1_dataset_curation/0_10X_mouse_cortex.csv"))


# retrieve data of WT or AD in which mice weeks old is between 7 and 60
setwd("~/brain_blast/All_seurat_object") # check existed GSM
f1 <- list.files()
gsm1 <- unlist(lapply(strsplit(f1, "_"), function(x) x[2]))

m <- subset(d, GSM %in% gsm1 & generalized_model %in% c("WT", "AD"))
m$weeks_old <- as.numeric(m$weeks_old)
m <- subset(m, weeks_old < 60 & weeks_old > 7)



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
                     database.path = file.path("data/metadata", sub.project, "0_ScTypeDB_mouse_v3.xlsx"))
    d <- DDQC.ScType(d, SNN.resolution = 1, run.DDQC = F, annotation = "After_DDQC_",
                     database.path = file.path("data/metadata", sub.project, "0_ScTypeDB_mouse_v3.xlsx"))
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
                          database.path = file.path("data/metadata", sub.project, "0_ScTypeDB_mouse_v3.xlsx"),  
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
                          database.path = file.path("data/metadata", sub.project, "0_ScTypeDB_mouse_v3.xlsx"),  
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
                          database.path = file.path("data/metadata", sub.project, "0_ScTypeDB_mouse_v3.xlsx"),  
                          database = "Oligodendrocytes", source_db = "GreenGS.2024")
        setwd(annotated.Olg.path)
        name <- gsub("original.rds", "oligodendrocyte.rds", i)
        saveRDS(mg, name)
      }
    }
    
    print(paste0(i, ": done"))
  }
}





