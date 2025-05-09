
barcodes_features_matrix <- function(target, barcodes = "barcodes.tsv", features = "features.tsv", matrix = "matrix.mtx", create_seurat_object = T, gene_column = 2, read_through_tsv = F, header = F) {
  matrix_file <- file.path(target, matrix)
  barcodes_file <- file.path(target, barcodes)
  features_file <- file.path(target, features)  # または features.tsv
  
  # 読み込み
  print("import data...")
  expression_matrix <- readMM(matrix_file)  # Matrix Market形式の行列
  
  if (read_through_tsv) {
    barcodes <- read.table(barcodes_file, header = header, row.names = 1, sep = ",")[, 1]
    features <- read.table(features_file, header = header, row.names = 1, sep = ",")
  } else {
    barcodes <- readLines(barcodes_file)
    features <- read.delim(features_file, header = header)
  }
  
  
  # 行列に行名と列名をつける（遺伝子が行、細胞が列）
  rownames(expression_matrix) <- features[, gene_column]  # 一般的には2列目が遺伝子名
  colnames(expression_matrix) <- barcodes
  
  duplicated_genes <- unique(features[duplicated(features[, gene_column]),2])
  rm_location <- c()
  if (length(duplicated_genes) > 0) {
    print("summing up count for duplicated genes...")
    for (gene in duplicated_genes) {
      location <- which(features[, gene_column] == gene)
      c <- apply(expression_matrix[location, ], 2, sum)
      expression_matrix[location[1], ] <- c
      rm_location <- c(rm_location, location[-1])
    }
    expression_matrix <- expression_matrix[-rm_location, ]
  }
  
  if (create_seurat_object) {
    # Seuratオブジェクトの作成
    print("create seurat object...")
    seurat_obj <- CreateSeuratObject(expression_matrix)
    
    return(seurat_obj)
  } else {
    return(expression_matrix)
  }
}


for_barcodes_features_matrix <- function(target, gsm, barcodes_char = "barcodes", features_char = "features", matrix_char = "matrix") {
  for (i in gsm) {
    print(i)
    f <- list.files(paste0("~/brain_blast/0_GSE_temp/", target))
    so <- barcodes_features_matrix(target, 
                                   barcodes = f[grepl(i, f) & grepl(barcodes_char, f)], 
                                   features = f[grepl(i, f) & grepl(features_char, f)], 
                                   matrix = f[grepl(i, f) & grepl(matrix_char, f)])
    
    print(paste0("saving seurat object as ", target, "_", i, "_original.rds", " ..."))
    saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
  }
}


convert_count_table <- function(target, files, gsm) {
  count <- 1
  for (f in files) {
    print(count)
    d <- fread(file.path(target, f), nrows = 3)
    cells <- colnames(d)[-1]
    sample <- unlist(lapply(strsplit(cells, "_"), function(x) x[1]))
    sample_prefix <- unique(sample)
    
    for (prefix in sample_prefix) {
      location <- which(sample == prefix)
      data <- fread(file.path(target, f), select = c(1, location + 1))
      genes <- data[, 1][[1]]
      data <- as.data.frame(data[, -1])
      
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
        genes <- genes[-rm_location]
      }
      
      rownames(data) <- genes
      so <- CreateSeuratObject(data)
      saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", gsm[count], "_original.rds"))
      count <- count + 1
    }
  }
}

convert_matrix_rownames <- function(d) {
  genes <- rownames(d)
  data <- d
  
  if (grepl("ENSMUS", genes[1])) {
    print("converting ensemble ID to symbol")
    mart <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")
    converted <- getBM(
      attributes = c("ensembl_gene_id", "external_gene_name"),
      filters = "ensembl_gene_id",
      values = genes,
      mart = mart
    )
    
    rm_location <- which(!(genes %in% converted$ensembl_gene_id)) # remove genes that cannot be converted to gene symbols
    genes <- converted$external_gene_name
    
    if (length(rm_location) > 0) {
      data <- data[-rm_location, ]
    }
  }
  
  duplicated_genes <- unique(genes[duplicated(genes)])
  rm_location <- c()
  if (length(duplicated_genes) > 0) {
    for (gene in duplicated_genes) {
      if (gene == "") {
        location <- which(genes == gene)
        rm_location <- c(rm_location, location)
      } else {
        location <- which(genes == gene)
        c <- apply(data[location, ], 2, sum)
        data[location[1], ] <- c
        rm_location <- c(rm_location, location[-1])
      }
    }
    data <- data[-rm_location, ]
    genes <- genes[-rm_location]
  }
  
  rownames(data) <- genes
  so <- CreateSeuratObject(data)
  
  return(so)
}


convert_table <- function(target, gsm) {
  for (i in gsm) {
    print(i)
    f <- list.files(paste0("~/brain_blast/0_GSE_temp/", target), full.names = T)
    data <- fread(f[grepl(i, f)])
    
    genes <- data$V1
    data <- as.data.frame(data[, -1])
    
    if (grepl("ENSMUS", genes[1])) {
      print("converting ensemble ID to symbol")
      mart <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")
      converted <- getBM(
        attributes = c("ensembl_gene_id", "external_gene_name"),
        filters = "ensembl_gene_id",
        values = genes,
        mart = mart
      )
      
      rm_location <- which(!(genes %in% converted$ensembl_gene_id)) # remove genes that cannot be converted to gene symbols
      genes <- converted$external_gene_name
      
      if (length(rm_location) > 0) {
        data <- data[-rm_location, ]
      }
    }
    
    duplicated_genes <- unique(genes[duplicated(genes)])
    rm_location <- c()
    if (length(duplicated_genes) > 0) {
      for (gene in duplicated_genes) {
        if (gene == "") {
          location <- which(genes == gene)
          rm_location <- c(rm_location, location)
        } else {
          location <- which(genes == gene)
          c <- apply(data[location, ], 2, sum)
          data[location[1], ] <- c
          rm_location <- c(rm_location, location[-1])
        }
      }
      data <- data[-rm_location, ]
      genes <- genes[-rm_location]
    }
    
    rownames(data) <- genes
    so <- CreateSeuratObject(data)
    print("saving seurat object...")
    saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
  }
}



folder_read_data <- function(target, gsm) {
  folders <- list.files(target)
  for (i in gsm) {
    folder <- folders[grepl(i, folders)]
    f <- list.files(file.path(target, folder))
    
    data <- Read10X(file.path(target, folder))
    
    so <- CreateSeuratObject(data)
    print(paste0("saving seurat object as ", target, "_", i, "_original.rds", " ..."))
    saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
  }
}


for_dot_tab_data <- function(target, gsm, sep = "\t") {
  f <- list.files(target)
  for (i in gsm) {
    data <- read.delim(paste0("~/brain_blast/0_GSE_temp/", target, "/", f[grepl(i, f)]), header = TRUE, sep = sep, stringsAsFactors = FALSE)
    so <- CreateSeuratObject(data)
    saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
  }
}




convert_gz_table <- function(target, gsm) {
  for (i in gsm) {
    print(i)
    f <- list.files(target, full.names = T)[grepl(i, list.files(target, full.names = T))]
    data <- read.table(f, header = T, row.names = 1)
    
    genes <- rownames(data)
    data <- as.data.frame(data)
    
    if (grepl("ENSMUS", genes[1])) {
      print("converting ensemble ID to symbol")
      mart <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")
      converted <- getBM(
        attributes = c("ensembl_gene_id", "external_gene_name"),
        filters = "ensembl_gene_id",
        values = genes,
        mart = mart
      )
      
      rm_location <- which(!(genes %in% converted$ensembl_gene_id)) # remove genes that cannot be converted to gene symbols
      genes <- converted$external_gene_name
      
      if (length(rm_location) > 0) {
        data <- data[-rm_location, ]
      }
    }
    
    duplicated_genes <- unique(genes[duplicated(genes)])
    rm_location <- c()
    if (length(duplicated_genes) > 0) {
      for (gene in duplicated_genes) {
        if (gene == "") {
          location <- which(genes == gene)
          rm_location <- c(rm_location, location)
        } else {
          location <- which(genes == gene)
          c <- apply(data[location, ], 2, sum)
          data[location[1], ] <- c
          rm_location <- c(rm_location, location[-1])
        }
      }
      data <- data[-rm_location, ]
      genes <- genes[-rm_location]
    }
    
    rownames(data) <- genes
    so <- CreateSeuratObject(data)
    print("saving seurat object...")
    saveRDS(so, paste0("~/brain_blast/All_seurat_object/", target, "_", i, "_original.rds"))
  }
}


