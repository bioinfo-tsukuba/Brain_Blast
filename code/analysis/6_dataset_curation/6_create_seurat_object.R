
###############################


## use hway/sc_igaku2 image!!!


###############################

library(data.table)
library(dplyr)
library(Seurat)
library(Matrix)
library(biomaRt)
library(rhdf5)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "6_dataset_curation"
STEP <- 6

setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


target_GSE <- read.csv(paste0("data/metadata/", sub.project, "/0_250404_hipp_AD_WT.csv"))
target_GSE <- subset(target_GSE, generalized_model %in% c("WT", "AD"))

# check weird genotype
unique(target_GSE[target_GSE$generalized_model == "AD", "genotype"])


# check which GSM is already converted to seurat objects
setwd("~/brain_blast/All_seurat_object")
file <- list.files()
gsms <- unlist(lapply(strsplit(file, "_"), function(x) x[2]))


# obtain GSM of WT and AD which has not been converted
target_df <- target_GSE[!(target_GSE$GSM %in% gsms), ]
target_gsms <- target_df$GSM
target_gses <- target_df$GSE
# > unique(target_gses) # on April 7 2025
# [1] "GSE133018" "GSE140793" "GSE142267" "GSE143796" "GSE150284" "GSE150508" "GSE150713" "GSE150934" "GSE153895" "GSE157985" "GSE159768" "GSE160512"
# [13] "GSE161340" "GSE164507" "GSE166261" cGSE167497" "GSE173242" "GSE179358" "GSE180138" "GSE180672" "GSE181678" "GSE182762" "GSE182764" "GSE185454"
# [25] "GSE189626" "GSE198835" "GSE202704" "GSE205936" "GSE212351" "GSE212576" "GSE213446" "GSE214733" "GSE215440" "GSE217854" "GSE217960" "GSE218728"
# [37] "GSE221215" "GSE221959" "GSE222785" "GSE226381" "GSE226382" "GSE226383" "GSE227515" "GSE233363" "GSE233461" "GSE235193" "GSE237885" "GSE242153"
# [49] "GSE242666" "GSE245201" "GSE248020" "GSE252835" "GSE254104" "GSE261458" "GSE266033" "GSE270139" "GSE274303" "GSE287769"

# > unique(target_gses) # on April 8 2025
# [1] "GSE159768" "GSE180138" "GSE182762" "GSE182764"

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


### below done...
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

