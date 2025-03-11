
pseudo.bulk.list <- function(d, target.cells, genes, metadata) {
  l <- do.call(cbind, lapply(d, function(x) {
    if (target.cells %in% colnames(x)) {
      x <- x[rownames(x) %in% genes, target.cells, drop = F]
      
      mat_aligned <- matrix(NA, 
                            nrow = length(genes), 
                            ncol = ncol(x))
      rownames(mat_aligned) <- genes
      mat_aligned[rownames(x), ] <- x[, 1]
      return(mat_aligned)
    }
  }))
  
  colnames(l) <- colnames(do.call(cbind, lapply(d, function(x) {
    if (target.cells %in% colnames(x)) {
      return(1)
    }
  })))
  
  l <- l[!(apply(l, 1, function(x) mean(x, na.rm = T)) %in% c(1, NaN)), ]
  
  m <- metadata
  rownames(m) <- metadata$GSM
  m <- m[colnames(l), c("GSE", "GSM", "weeks_old", "sex", "cell_or_nuclei", "generalized_model")]
  colnames(m) <- c("GSE", "GSM", "weeks_old", "sex", "scsn", "Model")
  
  return(list(pseudo.count = l, metadata = m))
}

