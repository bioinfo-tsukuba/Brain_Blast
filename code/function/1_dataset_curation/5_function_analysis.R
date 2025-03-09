

# Function to create Seurat object from a folder path
create_seurat_object <- function(folder_path, barcode.path, feature.path, mtx.path, project) {
  # Specify file paths based on folder path
  matrix_file <- file.path(folder_path, mtx.path)
  barcodes_file <- file.path(folder_path, barcode.path)
  features_file <- file.path(folder_path, feature.path)
  
  # Load the data
  matrix <- readMM(matrix_file)
  barcodes <- read.table(barcodes_file, header = FALSE, stringsAsFactors = FALSE, sep = "\t")
  features <- read.table(features_file, header = FALSE, stringsAsFactors = FALSE, sep = "\t")
  
  m <- as.matrix(matrix)
  gen <- features$V2
  duplicated_gen <- unique(gen[duplicated(gen)])
  
  gl <- list()
  for (i in duplicated_gen) {
    s <- colSums(m[gen == i, ])
    gl[[i]] <- s
  }
  gl <- do.call(rbind, gl)
  
  
  m <- m[!duplicated(gen), ]
  rownames(m) <- gen[!duplicated(gen)]
  colnames(m) <- barcodes$V1
  
  m[rownames(gl), ] <- gl
  
  # Create the Seurat object
  seurat_object <- CreateSeuratObject(counts = m, project = project)
  
  # Return the Seurat object
  return(seurat_object)
}

