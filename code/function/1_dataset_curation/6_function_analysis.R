# Check completed output
.gse_complete <- function(dir) {
  files <- file.path(dir, c(
    "barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"
  ))
  all(file.exists(files) &
        !is.na(file.info(files)$size) &
        file.info(files)$size > 0)
}

# TRUE if all values in matrix.mtx(.gz) are integers (raw counts)
.mtx_is_integer <- function(file) {
  con <- gzfile(file, "rt")
  header <- readLines(con, n = 1L)
  n_skip <- 1L
  repeat {
    line <- readLines(con, n = 1L)
    if (!length(line) || !startsWith(line, "%")) break
    n_skip <- n_skip + 1L
  }
  close(con)
  
  # %%MatrixMarket matrix <coordinate|array> <real|integer|pattern|complex> <general|...>
  fmt <- tolower(strsplit(trimws(header), "\\s+")[[1]])
  if (fmt[4] %in% c("integer", "pattern")) return(TRUE)
  
  size <- as.numeric(strsplit(trimws(line), "\\s+")[[1]])
  n_entries <- if (fmt[3] == "coordinate") size[3] else size[1] * size[2]
  if (!isTRUE(n_entries > 0)) return(TRUE)
  
  # values: 3rd column (coordinate) or 1st column (array)
  x <- data.table::fread(
    file, skip = n_skip + 1L, header = FALSE,
    select = if (fmt[3] == "coordinate") 3L else 1L, showProgress = FALSE
  )[[1]]
  if (is.integer(x) || inherits(x, "integer64")) return(TRUE)
  x <- x[!is.na(x)]
  is.numeric(x) && all(x == round(x))
}

# Downloaded / Already_exists -> No_count_data_available when matrix is not integer
.count_status <- function(dir, status = "Already_exists") {
  if (status %in% c("Downloaded", "Already_exists") &&
      !.mtx_is_integer(file.path(dir, "matrix.mtx.gz"))) {
    message(basename(dir), ": non-integer values in matrix")
    return("No_count_data_available")
  }
  status
}

# Download supplementary files only when missing
.gse_prepare <- function(gse, out_path, filenames, pattern) {
  dest_dir <- file.path(out_path, gse)
  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  
  paths <- file.path(dest_dir, filenames)
  if (!all(file.exists(paths) & !is.na(file.info(paths)$size) &
           file.info(paths)$size > 0)) {
    GEOquery::getGEOSuppFiles(
      gse, baseDir = out_path,
      makeDirectory = TRUE, filter_regex = pattern
    )
  }
  
  if (!all(file.exists(paths) & !is.na(file.info(paths)$size) &
           file.info(paths)$size > 0)) {
    stop("Missing supplementary files: ", gse)
  }
  
  dest_dir
}

.gse_prepare_quiet <- function(gse, out_path, filenames, pattern) {
  
  dest_dir <- file.path(out_path, gse)
  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  
  paths <- file.path(dest_dir, filenames)
  
  valid <- function(path) {
    file.exists(path) && isTRUE(file.info(path)$size > 0)
  }
  
  missing <- !vapply(paths, valid, logical(1))
  
  if (!any(missing)) return(dest_dir)
  
  files <- suppressMessages(
    GEOquery::getGEOSuppFiles(
      gse,
      fetch_files = FALSE,
      makeDirectory = FALSE,
      filter_regex = pattern
    )
  )
  
  for (f in filenames[missing]) {
    
    i <- match(f, basename(files$fname))
    if (is.na(i)) stop("Supplementary file not found: ", f)
    
    destfile <- file.path(dest_dir, f)
    tmpfile <- paste0(destfile, ".part")
    unlink(tmpfile)
    
    result <- utils::download.file(
      files$url[i],
      destfile = tmpfile,
      mode = "wb",
      quiet = TRUE
    )
    
    if (result != 0 || !valid(tmpfile)) {
      unlink(tmpfile)
      stop("Download failed: ", f)
    }
    
    if (!file.rename(tmpfile, destfile)) {
      stop("Cannot rename downloaded file: ", f)
    }
  }
  
  if (!all(vapply(paths, valid, logical(1)))) {
    stop("Incomplete supplementary files: ", gse)
  }
  
  dest_dir
}

# Write one GSM safely
.gse_export <- function(gsm, out_path, writer) {
  dest_dir <- file.path(out_path, gsm)
  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  
  if (.gse_complete(dest_dir)) return(.count_status(dest_dir, "Already_exists"))
  
  tmp_dir <- tempfile(paste0(".", gsm, "_"), tmpdir = out_path)
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  
  writer(tmp_dir)
  
  files <- c("barcodes.tsv", "features.tsv", "matrix.mtx")
  for (f in files) {
    R.utils::gzip(file.path(tmp_dir, f), overwrite = TRUE)
  }
  
  if (!.gse_complete(tmp_dir)) stop("Incomplete output: ", gsm)
  
  for (f in paste0(files, ".gz")) {
    src <- file.path(tmp_dir, f)
    dst <- file.path(dest_dir, f)
    if (file.exists(dst) && !file.remove(dst)) {
      stop("Cannot replace: ", dst)
    }
    if (!file.rename(src, dst)) stop("Cannot move: ", f)
  }
  
  .count_status(dest_dir, "Downloaded")
}

# Write dense expression matrix for one synthetic GSM
.gse_export_dense <- function(gsm, idx, expr, genes, barcodes,
                              out_path, gene_rows = NULL) {
  tryCatch({
    if (!length(idx)) stop("No cells assigned")
    
    .gse_export(gsm, out_path, function(dir) {
      if (is.null(gene_rows)) {
        x <- as.matrix(expr[, idx + 1L, with = FALSE])
      } else {
        x <- as.matrix(expr[gene_rows, idx + 1L, with = FALSE])
      }
      
      storage.mode(x) <- "numeric"
      Matrix::writeMM(
        Matrix::Matrix(x, sparse = TRUE),
        file.path(dir, "matrix.mtx")
      )
      
      writeLines(barcodes[idx], file.path(dir, "barcodes.tsv"))
      write.table(
        cbind(make.unique(genes), genes, "Gene Expression"),
        file.path(dir, "features.tsv"),
        sep = "\t", quote = FALSE,
        row.names = FALSE, col.names = FALSE
      )
    })
  }, error = function(e) {
    message(gsm, ": ", conditionMessage(e))
    "Failed"
  })
}

# Update DL_status and return df
.gse_update_status <- function(df, gse, statuses,
                               original_to_synthetic = NULL) {
  if (!"DL_status" %in% names(df)) df$DL_status <- ""
  
  ii <- which(!is.na(df$GSE) & df$GSE == gse)
  
  overall <- if (any(statuses == "Failed")) {
    "Failed"
  } else if (all(statuses == "Already_exists")) {
    "Already_exists"
  } else {
    "Downloaded"
  }
  
  # GSE-level fallback for original GSMs
  df$DL_status[ii] <- overall
  
  # Assign statuses to matching GSMs
  for (gsm in names(statuses)) {
    jj <- ii[which(df$GSM[ii] == gsm)]
    df$DL_status[jj] <- statuses[[gsm]]
  }
  
  # Optional mapping: original GSM -> synthetic GSM
  if (!is.null(original_to_synthetic)) {
    for (i in ii) {
      synthetic <- unname(original_to_synthetic[as.character(df$GSM[i])])
      if (length(synthetic) == 1L && !is.na(synthetic)) {
        df$DL_status[i] <- statuses[[synthetic]]
      }
    }
  }
  
  df
}

.gse_failed <- function(df, gse, e) {
  message(gse, ": ", conditionMessage(e))
  if (!"DL_status" %in% names(df)) df$DL_status <- ""
  df$DL_status[!is.na(df$GSE) & df$GSE == gse] <- "Failed"
  df
}

get_bfm_per_gsm <- function(gsms, df, out_path, typo_b = NULL, typo_f = NULL, typo_m = NULL, skip_quiet = F,
                            status_csv = "data/original_data/1_dataset_curation/curated_GSE_GSM/single_paired_info_with_status.csv") {
  for (gsm in unique(gsms)) {
    
    if (isTRUE(df$DL_status[df$GSM == gsm] %in% c("scRecounter_success", "Downloaded", "Already_exists"))) {
      if (!skip_quiet) {
        message(gsm, ": ", df$DL_status[df$GSM == gsm])
      }
      next
    }
    
    status <- tryCatch({
      files <- getGEOSuppFiles(
        gsm, fetch_files = FALSE, makeDirectory = FALSE
      )
      
      dest_dir <- file.path(out_path, gsm)
      dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
      
      n_downloaded <- 0
      
      types <- c("barcodes", "features", "matrix")
      if (!is.null(typo_b)) {
        types[1] <- typo_b
      }
      if (!is.null(typo_f)) {
        types[2] <- typo_f
      }
      if (!is.null(typo_m)) {
        types[3] <- typo_m
      }
      
      for (num in 1:3) {
        i <- grep(paste0("[._]", types[num], "\\."), files$fname)
        
        # Fallback: genes.tsv.gz -> features.tsv.gz
        if (num == 2 && length(i) == 0) {
          i <- grep("[._]genes\\.", files$fname)
        }
        if (length(i) != 1) stop("Missing or duplicate file: ", types[num])
        
        destfile <- file.path(
          dest_dir,
          paste0(c("barcodes", "features", "matrix")[num], if (num == 3) ".mtx.gz" else ".tsv.gz")
        )
        
        # Skip if already downloaded
        if (file.exists(destfile) && isTRUE(file.info(destfile)$size > 0)) next
        
        # Download to a temporary file first
        tmpfile <- paste0(destfile, ".part")
        unlink(tmpfile)
        
        result <- download.file(
          files$url[i], destfile = tmpfile,
          mode = "wb", quiet = TRUE
        )
        
        if (result != 0 || !isTRUE(file.info(tmpfile)$size > 0)) {
          stop("Download failed: ", types[num])
        }
        
        if (!file.rename(tmpfile, destfile)) {
          stop("File rename failed: ", types[num])
        }
        
        n_downloaded <- n_downloaded + 1
      }
      
      .count_status(dest_dir, if (n_downloaded == 0) "Already_exists" else "Downloaded")
      
    }, error = function(e) {
      message(gsm, ": ", conditionMessage(e))
      "Failed"
    })
    
    df$DL_status[df$GSM == gsm] <- status
    write.csv(df, status_csv, row.names = F)
    message(gsm, " -> ", status)
  }
  
  return(df)
}

unknown_correspondence_between_GSM_and_cellbarcode <- function(gse, out_path, df) {
  targets <- df$GSM[df$GSE %in% gse]
  
  if (!"DL_status" %in% names(df)) {
    df$DL_status <- ""
  }
  
  idx <- which(
    !is.na(df$GSE) & df$GSE %in% gse &
      !is.na(df$GSM) & df$GSM %in% targets
  )
  df$DL_status[idx] <- "Unknown_correspondence_between_GSM_and_cellbarcode"
  write.csv(df, paste0("data/original_data/1_dataset_curation/curated_GSE_GSM/single_paired_info_with_status.csv"), row.names = F)
  df
}


GSE314059_process <- function(gse, out_path, df) {
  stopifnot(gse == "GSE314059")
  
  gsm_map <- c(
    GSM9380799 = "mouse1",
    GSM9380800 = "mouse2",
    GSM9380801 = "mouse3"
  )
  
  gsms <- names(gsm_map)
  
  complete <- vapply(gsms, function(gsm) {
    .gse_complete(file.path(out_path, gsm))
  }, logical(1))
  
  statuses <- setNames(
    ifelse(complete, "Already_exists", "Failed"),
    gsms
  )
  for (gsm in gsms[complete]) {
    statuses[[gsm]] <- .count_status(file.path(out_path, gsm))
  }
  
  targets <- gsms[!complete]
  
  # Download individual GSM count matrix
  download_counts <- function(gsm, mouse) {
    
    filename <- paste0(
      gsm, "_longread_read_count_matrix_",
      mouse, "_gene_id.tsv.gz"
    )
    
    dest_dir <- file.path(out_path, gse)
    dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
    
    destfile <- file.path(dest_dir, filename)
    
    if (file.exists(destfile) &&
        isTRUE(file.info(destfile)$size > 0)) {
      return(destfile)
    }
    
    files <- suppressMessages(
      GEOquery::getGEOSuppFiles(
        gsm,
        fetch_files = FALSE,
        makeDirectory = FALSE,
        filter_regex = "longread_read_count_matrix_.*_gene_id\\.tsv\\.gz$"
      )
    )
    
    i <- which(basename(files$fname) == filename)
    if (length(i) != 1L) {
      stop("Count matrix not found: ", filename)
    }
    
    tmpfile <- paste0(destfile, ".part")
    unlink(tmpfile)
    on.exit(unlink(tmpfile), add = TRUE)
    
    result <- utils::download.file(
      files$url[i],
      destfile = tmpfile,
      mode = "wb",
      quiet = TRUE
    )
    
    if (result != 0 ||
        !isTRUE(file.info(tmpfile)$size > 0)) {
      stop("Download failed: ", filename)
    }
    
    if (!file.rename(tmpfile, destfile)) {
      stop("Cannot move downloaded file")
    }
    
    destfile
  }
  
  # Convert gene-level TSV to 10x format
  convert_counts <- function(file, dir) {
    
    expr <- data.table::fread(
      file,
      header = TRUE,
      check.names = FALSE,
      showProgress = FALSE
    )
    
    if (nrow(expr) == 0L || ncol(expr) < 2L) {
      stop("Invalid expression matrix")
    }
    
    row_ids <- as.character(expr[[1]])
    col_ids <- names(expr)[-1]
    
    # Detect matrix orientation
    is_gene <- function(x) {
      grepl("^ENSMUSG[0-9]+", x)
    }
    
    row_gene <- mean(is_gene(row_ids)) > 0.5
    col_gene <- mean(is_gene(col_ids)) > 0.5
    
    if (row_gene && !col_gene) {
      
      genes <- row_ids
      barcodes <- col_ids
      x <- as.matrix(expr[, -1, with = FALSE])
      
    } else if (col_gene && !row_gene) {
      
      genes <- col_ids
      barcodes <- row_ids
      x <- t(as.matrix(expr[, -1, with = FALSE]))
      
    } else {
      stop("Cannot determine matrix orientation")
    }
    
    rm(expr)
    
    if (anyNA(genes) || anyNA(barcodes) ||
        anyDuplicated(genes) ||
        anyDuplicated(barcodes)) {
      stop("Missing or duplicated gene/cell IDs")
    }
    
    storage.mode(x) <- "double"
    
    if (any(!is.finite(x)) || any(x < 0)) {
      stop("Invalid count values")
    }
    
    if (any(abs(x - round(x)) > 1e-8)) {
      stop("Non-integer values in count matrix")
    }
    
    x <- Matrix::Matrix(x, sparse = TRUE)
    
    Matrix::writeMM(
      x,
      file.path(dir, "matrix.mtx")
    )
    
    writeLines(
      barcodes,
      file.path(dir, "barcodes.tsv")
    )
    
    write.table(
      data.frame(
        id = genes,
        name = genes,
        type = "Gene Expression"
      ),
      file.path(dir, "features.tsv"),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE,
      col.names = FALSE
    )
  }
  
  # Process GSMs
  if (length(targets)) {
    
    pb <- utils::txtProgressBar(
      min = 0, max = length(targets), style = 3
    )
    on.exit(close(pb), add = TRUE)
    
    for (k in seq_along(targets)) {
      
      gsm <- targets[k]
      mouse <- unname(gsm_map[[gsm]])
      
      statuses[[gsm]] <- tryCatch({
        
        file <- download_counts(gsm, mouse)
        
        .gse_export(gsm, out_path, function(dir) {
          convert_counts(file, dir)
        })
        
      }, error = function(e) {
        message("\n", gsm, ": ", conditionMessage(e))
        "Failed"
      })
      
      utils::setTxtProgressBar(pb, k)
    }
  }
  
  # Update DL_status
  .gse_update_status(df, gse, statuses)
}


GSE127449_process <- function(gse, out_path, df) {
  stopifnot(gse == "GSE127449")
  
  prefix_map <- c(
    GSM3634414 = "ctx0323_p9",
    GSM3634415 = "ctx0323_p9_2",
    GSM3634416 = "ctx0323_p28",
    GSM3634417 = "ctx0323_p28_2"
  )
  
  gsms <- names(prefix_map)
  
  complete <- vapply(gsms, function(gsm) {
    .gse_complete(file.path(out_path, gsm))
  }, logical(1))
  
  statuses <- setNames(
    ifelse(complete, "Already_exists", "Failed"),
    gsms
  )
  for (gsm in gsms[complete]) {
    statuses[[gsm]] <- .count_status(file.path(out_path, gsm))
  }
  
  targets <- gsms[!complete]
  
  if (length(targets)) {
    tryCatch({
      
      pb <- utils::txtProgressBar(
        min = 0, max = length(targets) + 2L, style = 3
      )
      on.exit(close(pb), add = TRUE)
      
      # Download
      dest_dir <- .gse_prepare_quiet(
        gse, out_path,
        c(
          "GSE127449_microglia.barcode.tsv.gz",
          "GSE127449_microglia.genes.tsv.gz",
          "GSE127449_microglia.matrix.mtx.gz"
        ),
        "microglia\\.(barcode|genes|matrix)\\."
      )
      
      utils::setTxtProgressBar(pb, 1)
      
      # Barcodes
      barcodes <- data.table::fread(
        file.path(dest_dir, "GSE127449_microglia.barcode.tsv.gz"),
        header = FALSE,
        showProgress = FALSE
      )[[1]]
      
      prefix <- sub("\\..*$", "", barcodes)
      
      missing <- setdiff(unname(prefix_map), unique(prefix))
      
      if (length(missing)) {
        stop(
          "Unknown sample prefixes: ",
          paste(missing, collapse = ", ")
        )
      }
      
      groups <- lapply(prefix_map, function(p) {
        which(prefix == p)
      })
      
      stopifnot(
        all(lengths(groups) > 0),
        !anyDuplicated(barcodes)
      )
      
      # Features
      genes <- data.table::fread(
        file.path(dest_dir, "GSE127449_microglia.genes.tsv.gz"),
        header = FALSE,
        showProgress = FALSE
      )
      
      if (ncol(genes) == 1L) {
        features <- data.frame(
          id = make.unique(as.character(genes[[1]])),
          name = genes[[1]],
          type = "Gene Expression"
        )
      } else {
        features <- data.frame(
          id = genes[[1]],
          name = genes[[2]],
          type = "Gene Expression"
        )
      }
      
      # Read original count matrix
      con <- gzfile(
        file.path(dest_dir, "GSE127449_microglia.matrix.mtx.gz"),
        "rt"
      )
      
      x <- tryCatch(
        Matrix::readMM(con),
        finally = close(con)
      )
      
      x <- as(x, "dgCMatrix")
      
      stopifnot(
        nrow(x) == nrow(features),
        ncol(x) == length(barcodes)
      )
      
      if (any(!is.finite(x@x)) ||
          any(x@x < 0) ||
          any(abs(x@x - round(x@x)) > 1e-8)) {
        stop("Matrix is not a valid nonnegative count matrix")
      }
      
      utils::setTxtProgressBar(pb, 2)
      
      # Export each GSM
      for (k in seq_along(targets)) {
        
        gsm <- targets[k]
        idx <- groups[[gsm]]
        
        statuses[[gsm]] <- tryCatch({
          
          .gse_export(gsm, out_path, function(dir) {
            
            Matrix::writeMM(
              x[, idx, drop = FALSE],
              file.path(dir, "matrix.mtx")
            )
            
            writeLines(
              barcodes[idx],
              file.path(dir, "barcodes.tsv")
            )
            
            write.table(
              features,
              file.path(dir, "features.tsv"),
              sep = "\t",
              quote = FALSE,
              row.names = FALSE,
              col.names = FALSE
            )
          })
          
        }, error = function(e) {
          message("\n", gsm, ": ", conditionMessage(e))
          "Failed"
        })
        
        utils::setTxtProgressBar(pb, k + 2L)
      }
      
    }, error = function(e) {
      message("\n", gse, ": ", conditionMessage(e))
    })
  }
  
  # Update DL_status
  if (!"DL_status" %in% names(df)) {
    df$DL_status <- ""
  }
  
  for (gsm in gsms) {
    ii <- !is.na(df$GSE) & !is.na(df$GSM) &
      df$GSE == gse & df$GSM == gsm
    
    df$DL_status[ii] <- statuses[[gsm]]
  }
  
  return(df)
}


GSE173293_process <- function(gse, out_path, df, chunk_size = 200000L) {
  stopifnot(gse == "GSE173293", chunk_size >= 1L)
  
  gsm <- "GSM5265026"
  
  statuses <- c(
    GSM5265026 = "Failed",
    GSM5265027 = "Skipped"
  )
  
  tryCatch({
    
    # Skip if already completed
    if (.gse_complete(file.path(out_path, gsm))) {
      statuses[[gsm]] <- .count_status(file.path(out_path, gsm))
      message(gsm, " -> ", statuses[[gsm]])
      return(.gse_update_status(df, gse, statuses))
    }
    
    # Download h5ad
    dest_dir <- .gse_prepare_quiet(
      gse, out_path,
      "GSE173293_Phf2_Annotated_clusters.h5ad.gz",
      "Phf2_Annotated_clusters\\.h5ad\\.gz$"
    )
    
    gz <- file.path(
      dest_dir, "GSE173293_Phf2_Annotated_clusters.h5ad.gz"
    )
    h5 <- sub("\\.gz$", "", gz)
    
    if (!file.exists(h5)) {
      R.utils::gunzip(gz, destname = h5, remove = FALSE)
    }
    
    # Read sample annotation from h5ad
    sample_codes <- rhdf5::h5read(h5, "/obs/Samples")
    sample_categories <- rhdf5::h5read(
      h5, "/obs/__categories/Samples"
    )
    obs_barcodes <- rhdf5::h5read(h5, "/obs/_index")
    
    sample_labels <- sample_categories[sample_codes + 1L]
    
    stopifnot(
      length(sample_labels) == length(obs_barcodes),
      "Phf2_contr" %in% sample_categories,
      !anyNA(sample_labels)
    )
    
    control_barcodes <- obs_barcodes[
      sample_labels == "Phf2_contr"
    ]
    
    stopifnot(
      length(control_barcodes) == 7898L,
      !anyDuplicated(control_barcodes),
      all(grepl("-1$", control_barcodes))
    )
    
    # Download original 10x matrix
    .gse_prepare(
      gse, out_path,
      c(
        "GSE173293_barcodes.tsv.gz",
        "GSE173293_features.tsv.gz",
        "GSE173293_matrix.mtx.gz"
      ),
      "GSE173293_(barcodes|features|matrix)\\."
    )
    
    # Read original barcodes
    barcodes <- data.table::fread(
      file.path(dest_dir, "GSE173293_barcodes.tsv.gz"),
      header = FALSE
    )[[1]]
    
    # Match control barcodes to original matrix
    idx <- match(control_barcodes, barcodes)
    
    if (anyNA(idx)) {
      stop("Some control barcodes are missing from original matrix")
    }
    if (anyDuplicated(idx)) {
      stop("Duplicated control barcode indices")
    }
    
    idx <- sort(idx)
    
    # Original column index -> new column index
    new_idx <- integer(length(barcodes))
    new_idx[idx] <- seq_along(idx)
    
    # Read original features
    fcon <- gzfile(
      file.path(dest_dir, "GSE173293_features.tsv.gz"),
      "rt"
    )
    features <- readLines(fcon)
    close(fcon)
    
    # Export control GSM
    pb <- utils::txtProgressBar(min = 0, max = 1, style = 3)
    on.exit(try(close(pb), silent = TRUE), add = TRUE)
    statuses[[gsm]] <- .gse_export(
      gsm, out_path, function(dir) {
        
        writeLines(
          barcodes[idx],
          file.path(dir, "barcodes.tsv")
        )
        
        writeLines(
          features,
          file.path(dir, "features.tsv")
        )
        
        # Stream original matrix
        input <- gzfile(
          file.path(dest_dir, "GSE173293_matrix.mtx.gz"),
          "rt"
        )
        on.exit(try(close(input), silent = TRUE), add = TRUE)
        
        first <- readLines(input, n = 1L)
        
        if (!grepl(
          "^%%MatrixMarket matrix coordinate integer general$",
          first, ignore.case = TRUE
        )) {
          stop("Expected integer coordinate Matrix Market format")
        }
        
        # Skip comments
        repeat {
          line <- readLines(input, n = 1L)
          if (!length(line)) stop("Invalid MTX header")
          if (!startsWith(line, "%")) break
        }
        
        dims <- scan(text = line, quiet = TRUE)
        
        stopifnot(
          length(dims) == 3L,
          dims[1] == length(features),
          dims[2] == length(barcodes)
        )
        
        output <- file(
          file.path(dir, "matrix.mtx"), "w+b"
        )
        on.exit(try(close(output), silent = TRUE), add = TRUE)
        
        writeLines(c(
          "%%MatrixMarket matrix coordinate integer general",
          "%"
        ), output)
        
        # Reserve space for NNZ
        header_pos <- seek(output)
        
        make_header <- function(nnz) {
          sprintf(
            "%d %d %020.0f",
            length(features), length(idx), nnz
          )
        }
        
        writeLines(make_header(0), output)
        
        nnz <- 0
        processed <- 0
        block_number <- 0L
        
        repeat {
          
          lines <- readLines(input, n = chunk_size)
          if (!length(lines)) break
          
          x <- data.table::fread(
            text = paste(lines, collapse = "\n"),
            header = FALSE,
            col.names = c("i", "j", "count")
          )
          
          if (anyNA(x$i) || anyNA(x$j) ||
              any(x$j < 1 | x$j > length(barcodes)) ||
              any(x$i < 1 | x$i > length(features))) {
            stop("Invalid matrix coordinates")
          }
          
          # Remap columns to control-only matrix
          j <- new_idx[x$j]
          keep <- which(j > 0L)
          
          if (length(keep)) {
            writeLines(
              paste(x$i[keep], j[keep], x$count[keep]),
              output
            )
            nnz <- nnz + length(keep)
          }
          
          processed <- processed + nrow(x)
          
          utils::setTxtProgressBar(
            pb,
            0.95 * processed / dims[3]
          )
          
        }
        
        if (processed != dims[3]) {
          stop("Matrix entry count mismatch")
        }
        
        # Update NNZ in Matrix Market header
        flush(output)
        seek(output, where = header_pos, origin = "start")
        writeLines(make_header(nnz), output)
        flush(output)
        close(output)
        close(input)
      }
    )
    utils::setTxtProgressBar(pb, 1)
    
    message(gsm, " -> ", statuses[[gsm]])
    message("GSM5265027 -> Skipped")
    
    .gse_update_status(df, gse, statuses)
    
  }, error = function(e) {
    message(gse, ": ", conditionMessage(e))
    .gse_update_status(df, gse, statuses)
  })
}


GSE185862_process <- function(gse, out_path, df, chunk_size = 2000L) {
  stopifnot(gse == "GSE185862", chunk_size >= 1L)
  
  tryCatch({
    gsms <- unique(na.omit(as.character(df$GSM[df$GSE == gse & (df$DL_status %in% c("Failed", ""))])))
    if (!length(gsms)) stop("No GSMs found in df")
    
    # Skip entire GSE when all GSM outputs exist
    complete <- vapply(gsms, function(gsm) {
      .gse_complete(file.path(out_path, gsm))
    }, logical(1))
    
    if (all(complete)) {
      statuses <- vapply(gsms, function(gsm) .count_status(file.path(out_path, gsm)), character(1))
      for (gsm in gsms) message(gsm, " -> ", statuses[[gsm]])
      return(.gse_update_status(df, gse, statuses))
    }
    
    dest_dir <- .gse_prepare(
      gse, out_path,
      c("GSE185862_metadata_10x.csv.gz",
        "GSE185862_sample_group_mapping.csv.gz"),
      "metadata_10x|sample_group_mapping|10x_readme"
    )
    
    meta <- data.table::fread(
      file.path(dest_dir, "GSE185862_metadata_10x.csv.gz")
    )
    mapping <- data.table::fread(
      file.path(dest_dir, "GSE185862_sample_group_mapping.csv.gz")
    )
    
    geo <- GEOquery::getGEO(gse, GSEMatrix = FALSE)
    gsm_list <- GEOquery::GSMList(geo)
    if (!all(gsms %in% names(gsm_list))) {
      stop("Some GSMs are missing from GEO")
    }
    
    gsm_info <- data.table::data.table(
      GSM = gsms,
      sample_group = vapply(
        gsm_list[gsms],
        function(x) GEOquery::Meta(x)$title[1],
        character(1)
      )
    )
    
    target_samples <- merge(
      gsm_info, mapping,
      by = "sample_group", all.x = TRUE,
      allow.cartesian = TRUE
    )
    
    meta[, sample := sub(
      "_S[0-9]+_L[0-9]+_I1_[0-9]+\\.fastq\\.gz$",
      "", expected_i1_fastq
    )]
    
    stopifnot(
      !anyNA(target_samples$sample),
      !anyDuplicated(target_samples$sample)
    )
    
    cell_mapping <- merge(
      meta[, .(Barcode = sample_name, sample)],
      target_samples[, .(sample, GSM)],
      by = "sample"
    )
    
    # .gse_prepare(
    #   gse, out_path,
    #   "GSE185862_expression_matrix_10x.hdf5",
    #   "expression_matrix_10x\\.hdf5$"
    # )
    
    h5 <- file.path(dest_dir, "GSE185862_expression_matrix_10x.hdf5")
    genes <- rhdf5::h5read(h5, "/data/gene")
    h5_barcodes <- rhdf5::h5read(h5, "/data/samples")
    
    cell_mapping[, h5_idx := match(Barcode, h5_barcodes)]
    stopifnot(!anyNA(cell_mapping$h5_idx))
    
    statuses <- setNames(rep("Failed", length(gsms)), gsms)
    
    for (gsm in gsms) {
      statuses[[gsm]] <- tryCatch({
        cm <- cell_mapping[GSM == gsm][order(h5_idx)]
        idx <- cm$h5_idx
        
        if (!length(idx)) stop("No mapped cells")
        
        .gse_export(gsm, out_path, function(dir) {
          writeLines(cm$Barcode, file.path(dir, "barcodes.tsv"))
          
          write.table(
            cbind(make.unique(genes), genes, "Gene Expression"),
            file.path(dir, "features.tsv"),
            sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE
          )
          
          con <- file(file.path(dir, "matrix.mtx"), "w+b")
          on.exit(try(close(con), silent = TRUE), add = TRUE)
          
          writeLines(c(
            "%%MatrixMarket matrix coordinate integer general",
            "%"
          ), con)
          
          header_pos <- seek(con)
          header <- function(nnz) {
            sprintf("%d %d %020.0f", length(genes), length(idx), nnz)
          }
          writeLines(header(0), con)
          
          nnz <- 0
          
          cat("\n", gsm, " (", length(idx), " cells)\n", sep = "")
          pb <- txtProgressBar(min = 0, max = length(idx), style = 3)
          on.exit(try(close(pb), silent = TRUE), add = TRUE)
          
          for (k in seq(1L, length(idx), by = chunk_size)) {
            j <- k:min(k + chunk_size - 1L, length(idx))
            
            x <- t(rhdf5::h5read(
              h5, "/data/counts",
              index = list(idx[j], NULL)
            ))
            s <- summary(Matrix::Matrix(x, sparse = TRUE))
            
            if (nrow(s) > 0) {
              writeLines(
                sprintf("%d %d %.0f", s$i, s$j + k - 1L, s$x),
                con
              )
              nnz <- nnz + nrow(s)
            }
            
            rm(x, s)
            setTxtProgressBar(pb, min(k + chunk_size - 1L, length(idx)))
          }
          
          flush(con)
          seek(con, where = header_pos, origin = "start")
          writeLines(header(nnz), con)
          close(con)
        })
      }, error = function(e) {
        message(gsm, ": ", conditionMessage(e))
        "Failed"
      })
      
      message("\n", gsm, " -> ", statuses[[gsm]])
    }
    
    .gse_update_status(df, gse, statuses)
  }, error = function(e) .gse_failed(df, gse, e))
}

GSE104323_process <- function(gse, out_path, df) {
  stopifnot(gse == "GSE104323")
  
  tryCatch({
    dest_dir <- .gse_prepare(
      gse, out_path,
      c("GSE104323_10X_expression_data_V2.tab.gz",
        "GSE104323_metadata_barcodes_24185cells.txt.gz"),
      "10X_expression_data_V2|metadata_barcodes"
    )
    
    expr <- data.table::fread(
      file.path(dest_dir, "GSE104323_10X_expression_data_V2.tab.gz")
    )
    meta <- data.table::fread(
      file.path(dest_dir, "GSE104323_metadata_barcodes_24185cells.txt.gz"),
      sep = "\t", fill = TRUE
    )
    
    genes <- expr[[1]]
    barcodes <- names(expr)[-1]
    idx_meta <- match(barcodes, meta[[1]])
    stopifnot(!anyNA(idx_meta))
    
    age <- meta$`characteristics: age`[idx_meta]
    
    age_to_gsm <- c(
      "E16.5" = "GSM000007",
      "P0"    = "GSM000008",
      "P120"  = "GSM000009",
      "P132"  = "GSM000010",
      "P18"   = "GSM000011",
      "P19"   = "GSM000012",
      "P23"   = "GSM000013",
      "P5"    = "GSM000014"
    )
    
    synthetic_gsm <- unname(age_to_gsm[age])
    groups <- split(
      which(!is.na(synthetic_gsm)),
      synthetic_gsm[!is.na(synthetic_gsm)]
    )
    
    mapping <- data.frame(
      Barcode = barcodes, Age = age, GSM = synthetic_gsm
    )
    write.csv(
      mapping, file.path(dest_dir, paste0(gse, "_synthetic_mapping.csv")),
      row.names = FALSE
    )
    
    statuses <- sapply(names(groups), function(gsm) {
      status <- .gse_export_dense(
        gsm, groups[[gsm]], expr, genes, barcodes, out_path
      )
      message(gsm, " -> ", status)
      status
    }, USE.NAMES = TRUE)
    
    if (!length(statuses)) stop("No synthetic GSM groups found")
    
    .gse_update_status(df, gse, statuses)
  }, error = function(e) .gse_failed(df, gse, e))
}


GSE95315_process <- function(gse, out_path, df) {
  stopifnot(gse == "GSE95315")
  
  tryCatch({
    dest_dir <- .gse_prepare(
      gse, out_path,
      "GSE95315_10X_expression_data_v2.tab.gz",
      "10X_expression_data_v2"
    )
    
    expr <- data.table::fread(
      file.path(dest_dir, "GSE95315_10X_expression_data_v2.tab.gz")
    )
    
    genes <- expr$cellid[-(1:2)]
    barcodes <- names(expr)[-1]
    
    age <- as.numeric(sub(
      "\\*$", "",
      unlist(expr[1, -1, with = FALSE])
    ))
    
    groups <- list(
      GSM000003 = which(age < 14 | age > 28),
      GSM000004 = which(age > 14 & age < 28)
    )
    
    mapping <- data.frame(
      Barcode = barcodes,
      Age = age,
      GSM = ifelse(
        age < 14 | age > 28, "GSM000003",
        ifelse(age > 14 & age < 28, "GSM000004", NA)
      )
    )
    
    write.csv(
      mapping, file.path(dest_dir, paste0(gse, "_synthetic_mapping.csv")),
      row.names = FALSE
    )
    
    statuses <- sapply(names(groups), function(gsm) {
      status <- .gse_export_dense(
        gsm, groups[[gsm]], expr, genes, barcodes, out_path,
        gene_rows = seq.int(3L, nrow(expr))
      )
      message(gsm, " -> ", status)
      status
    }, USE.NAMES = TRUE)
    
    .gse_update_status(df, gse, statuses)
  }, error = function(e) .gse_failed(df, gse, e))
}


GSE99888_process <- function(gse, out_path, df,
                             annotation_file = "data/original_data/1_dataset_curation/manually_annotated_data/4_261005_missed_GSEs.csv", 
                             gsm_title_file = "data/original_data/1_dataset_curation/curated_GSE/GSE99888.csv") {
  stopifnot(gse == "GSE99888")
  
  tryCatch({
    colns <- c("GSE", "GSM", "Age", "Note")
    
    d1 <- read.csv(annotation_file)[, colns]
    d1 <- d1[!duplicated(d1$GSM), ]
    d1 <- d1[
      !grepl("gemma_label=", d1$Note) |
        grepl("gemma_label=1", d1$Note),
    ]
    
    gse_d1 <- d1[d1$GSE == gse, ]
    age_num <- suppressWarnings(as.numeric(gse_d1$Age))
    
    artificial_gsm_5 <- gse_d1$GSM[which(age_num < 5)]
    artificial_gsm_6 <- gse_d1$GSM[which(age_num > 5)]
    
    gse_df <- read.csv(gsm_title_file)[, c("GSM", "GSM_title")]
    
    dest_dir <- .gse_prepare(
      gse, out_path,
      "GSE99888_gene_expression.tab.gz",
      "gene_expression"
    )
    
    expr <- data.table::fread(
      file.path(dest_dir, paste0(gse, "_gene_expression.tab.gz"))
    )
    
    genes <- expr[[1]]
    barcodes <- names(expr)[-1]
    
    original_gsm <- gse_df$GSM[
      match(barcodes, gse_df$GSM_title)
    ]
    stopifnot(!anyNA(original_gsm))
    
    groups <- list(
      GSM000005 = which(original_gsm %in% artificial_gsm_5),
      GSM000006 = which(original_gsm %in% artificial_gsm_6)
    )
    
    mapping <- data.frame(
      Barcode = barcodes,
      Original_GSM = original_gsm,
      Age = d1$Age[match(original_gsm, d1$GSM)],
      GSM = ifelse(
        original_gsm %in% artificial_gsm_5, "GSM000005",
        ifelse(original_gsm %in% artificial_gsm_6, "GSM000006", NA)
      )
    )
    
    write.csv(
      mapping, file.path(dest_dir, paste0(gse, "_synthetic_mapping.csv")),
      row.names = FALSE
    )
    
    statuses <- sapply(names(groups), function(gsm) {
      status <- .gse_export_dense(
        gsm, groups[[gsm]], expr, genes, barcodes, out_path
      )
      message(gsm, " -> ", status)
      status
    }, USE.NAMES = TRUE)
    
    # Map original GSM statuses to their synthetic GSM
    original_map <- setNames(
      mapping$GSM, mapping$Original_GSM
    )
    original_map <- original_map[!duplicated(names(original_map))]
    
    .gse_update_status(
      df, gse, statuses,
      original_to_synthetic = original_map
    )
  }, error = function(e) .gse_failed(df, gse, e))
}


# gse <- "GSE185862"
# dest_dir <- file.path(out_path, gse)
# gsms <- df$GSM[df$GSE == gse]
# h5 <- file.path(dest_dir, "GSE185862_metadata_10x.csv.gz")
# if(!file.exists(h5)) {
#   getGEOSuppFiles(gse, baseDir = out_path, makeDirectory = TRUE, filter_regex = "metadata_10x|sample_group_mapping|10x_readme")
# }
# meta <- fread(file.path(dest_dir, "GSE185862_metadata_10x.csv.gz"))
# mapping <- fread(file.path(dest_dir, "GSE185862_sample_group_mapping.csv.gz"))
# geo <- getGEO("GSE185862", GSEMatrix = FALSE)
# gsm_info <- data.table(GSM = gsms,sample_group = vapply(GSMList(geo)[gsms],function(x) Meta(x)$title[1],character(1)))
# target_samples <- merge(gsm_info, mapping, by = "sample_group", all.x = TRUE, allow.cartesian = TRUE)
# meta[, sample := sub("_S[0-9]+_L[0-9]+_I1_[0-9]+\\.fastq\\.gz$", "", expected_i1_fastq)]
# sum(meta$sample %in% target_samples$sample)
# stopifnot(!anyDuplicated(target_samples$sample))
# cell_mapping <- merge(meta[, .(Barcode = sample_name, sample)], target_samples[, .(sample, GSM)], by = "sample")
# 
# dest_dir <- file.path(out_path, gse)
# h5 <- file.path(dest_dir, "GSE185862_expression_matrix_10x.hdf5")
# if(!file.exists(h5)) {
#   getGEOSuppFiles(gse, baseDir = out_path, makeDirectory = TRUE, filter_regex = "expression_matrix_10x\\.hdf5$") # 5.5GB
# }
# genes <- h5read(h5, "/data/gene")
# h5_barcodes <- h5read(h5, "/data/samples")
# cell_mapping[, h5_idx := match(Barcode, h5_barcodes)]
# stopifnot(!anyNA(cell_mapping$h5_idx))
# for (gsm in unique(cell_mapping$GSM)) {
#   cm <- cell_mapping[GSM == gsm][order(h5_idx)]
#   idx <- cm$h5_idx
#   dir <- file.path(out_path, gsm)
#   dir.create(dir, recursive = TRUE, showWarnings = FALSE)
#   writeLines(cm$Barcode, file.path(dir, "barcodes.tsv"))
#   write.table(cbind(make.unique(genes), genes, "Gene Expression"), file.path(dir, "features.tsv"),
#               sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
#   con <- file(file.path(dir, "matrix.mtx"), "w+b")
#   writeLines(c("%%MatrixMarket matrix coordinate integer general", "%"), con)
#   
#   header_pos <- seek(con)
#   header <- function(nnz) sprintf("%d %d %020.0f", length(genes), length(idx), nnz)
#   writeLines(header(0), con)
#   nnz <- 0
#   pb <- txtProgressBar(min = 0, max = length(idx), style = 3)
#   for (k in seq(1L, length(idx), by = 2000L)) {
#     j <- k:min(k + 1999L, length(idx))
#     x <- t(h5read(h5, "/data/counts", index = list(idx[j], NULL)))
#     s <- summary(Matrix(x, sparse = TRUE))
#     if (nrow(s) > 0) {
#       writeLines(sprintf("%d %d %.0f", s$i, s$j + k - 1L, s$x), con)
#       nnz <- nnz + nrow(s)
#     }
#     setTxtProgressBar(pb, min(k + 1999L, length(idx)))
#   }
#   close(pb)
#   seek(con, where = header_pos, origin = "start")
#   writeLines(header(nnz), con)
#   close(con)
#   for (f in c("barcodes.tsv", "features.tsv", "matrix.mtx")) {
#     R.utils::gzip(file.path(dir, f), overwrite = TRUE)
#   }
#   message(gsm, ": ", length(idx), " cells exported")
# }
# 
# 
# 
# gse <- "GSE104323"
# {
#   getGEOSuppFiles(gse, baseDir = out_path, makeDirectory = TRUE, filter_regex = "10X_expression_data_V2|metadata_barcodes")
#   dest_dir <- file.path(out_path, gse)
#   expr <- fread(file.path(dest_dir, "GSE104323_10X_expression_data_V2.tab.gz"))
#   meta <- fread(file.path(dest_dir, "GSE104323_metadata_barcodes_24185cells.txt.gz"), sep = "\t", fill = TRUE)
#   genes <- expr[[1]]
#   barcodes <- names(expr)[-1]
#   idx_meta <- match(barcodes, meta[[1]])
#   stopifnot(!anyNA(idx_meta))
#   age <- meta$`characteristics: age`[idx_meta]
#   age_to_gsm <- c("E16.5" = "GSM000007", "P0" = "GSM000008", "P120" = "GSM000009", "P132" = "GSM000010",
#                   "P18" = "GSM000011", "P19" = "GSM000012", "P23" = "GSM000013", "P5" = "GSM000014")
#   synthetic_gsm <- unname(age_to_gsm[age])
#   groups <- split(which(!is.na(synthetic_gsm)), synthetic_gsm[!is.na(synthetic_gsm)])
#   for (gsm in names(groups)) {
#     idx <- groups[[gsm]]
#     dir <- file.path(out_path, gsm)
#     dir.create(dir, recursive = TRUE, showWarnings = FALSE)
#     x <- as.matrix(expr[, idx + 1L, with = FALSE])
#     storage.mode(x) <- "numeric"
#     writeMM(Matrix(x, sparse = TRUE), file.path(dir, "matrix.mtx"))
#     writeLines(barcodes[idx], file.path(dir, "barcodes.tsv"))
#     write.table(cbind(make.unique(genes), genes, "Gene Expression"), file.path(dir, "features.tsv"),
#                 sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
#     for (f in c("matrix.mtx", "barcodes.tsv", "features.tsv")) {
#       R.utils::gzip(file.path(dir, f), overwrite = TRUE)
#     }
#   }
#   mapping <- data.frame(Barcode = barcodes, Age = age, GSM = synthetic_gsm)
#   write.csv(mapping, file.path(out_path, gse, paste0(gse, "_synthetic_mapping.csv")), row.names = FALSE)
# }
# 
# gse <- "GSE95315"
# {
#   dest_dir <- file.path(out_path, gse)
#   dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
#   getGEOSuppFiles(gse, baseDir = out_path, makeDirectory = TRUE, filter_regex = "10X_expression_data_v2")
#   file <- file.path(out_path, "GSE95315", "GSE95315_10X_expression_data_v2.tab.gz")
#   expr <- fread(file)
#   genes <- expr$cellid[-(1:2)]
#   barcodes <- names(expr)[-1]
#   age <- as.numeric(sub("\\*$", "", unlist(expr[1, -1, with = FALSE])))
#   groups <- list(GSM000003 = which(age < 14 | age > 28), GSM000004 = which(age > 14 & age < 28))
#   for (gsm in names(groups)) {
#     idx <- groups[[gsm]]
#     dir <- file.path(out_path, gsm)
#     dir.create(dir, recursive = TRUE, showWarnings = FALSE)
#     x <- as.matrix(expr[-(1:2), idx + 1L, with = FALSE])
#     storage.mode(x) <- "numeric"
#     writeMM(Matrix(x, sparse = TRUE), file.path(dir, "matrix.mtx"))
#     writeLines(barcodes[idx], file.path(dir, "barcodes.tsv"))
#     write.table(cbind(make.unique(genes), genes, "Gene Expression"), file.path(dir, "features.tsv"),
#                 sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
#     for (f in c("matrix.mtx", "barcodes.tsv", "features.tsv")) {
#       R.utils::gzip(file.path(dir, f), overwrite = TRUE)
#     }
#   }
#   mapping <- data.frame(Barcode = barcodes, Age = age, GSM = ifelse(age < 14 | age > 28, "GSM000003", ifelse(age > 14 & age < 28, "GSM000004", NA)))
#   write.csv(mapping, file.path(out_path, "GSE95315", "GSE95315_synthetic_mapping.csv"), row.names = FALSE)
# }
# 
# gse <- "GSE99888"
# {
#   colns <- c("GSE", "GSM", "Age", "Note")
#   d1 <- read.csv("data/original_data/1_dataset_curation/manually_annotated_data/4_261005_missed_GSEs.csv")[,colns]
#   d1 <- d1[!duplicated(d1$GSM), ]
#   d1 <- d1[!grepl("gemma_label=", d1$Note) | grepl("gemma_label=1", d1$Note), ]
#   
#   artificial_gsm_5 <- d1 %>% filter(GSE == gse) %>% filter(as.numeric(Age) < 5)
#   artificial_gsm_5 <- artificial_gsm_5$GSM
#   artificial_gsm_6 <- d1 %>% filter(GSE == gse) %>% filter(as.numeric(Age) > 5)
#   artificial_gsm_6 <- artificial_gsm_6$GSM
#   
#   gse_df <- read.csv("data/original_data/1_dataset_curation/curated_GSE/GSE99888.csv")[,c("GSM", "GSM_title")]
#   
#   dest_dir <- file.path(out_path, gse)
#   dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
#   getGEOSuppFiles(gse, baseDir = out_path, makeDirectory = TRUE, filter_regex = "gene_expression")
#   file <- file.path(out_path, gse, paste0(gse, "_gene_expression.tab.gz"))
#   expr <- fread(file)
#   genes <- expr[[1]]
#   barcodes <- names(expr)[-1]
#   original_gsm <- gse_df$GSM[match(barcodes, gse_df$GSM_title)]
#   stopifnot(!anyNA(original_gsm))
#   groups <- list(GSM000005 = which(original_gsm %in% artificial_gsm_5), GSM000006 = which(original_gsm %in% artificial_gsm_6))
#   print(sapply(groups, length))
#   for (gsm in names(groups)) {
#     idx <- groups[[gsm]]
#     dir <- file.path(out_path, gsm)
#     dir.create(dir, recursive = TRUE, showWarnings = FALSE)
#     x <- as.matrix(expr[, idx + 1L, with = FALSE])
#     storage.mode(x) <- "numeric"
#     writeMM(Matrix(x, sparse = TRUE), file.path(dir, "matrix.mtx"))
#     writeLines(barcodes[idx], file.path(dir, "barcodes.tsv"))
#     write.table(cbind(make.unique(genes), genes, "Gene Expression"),
#                 file.path(dir, "features.tsv"),
#                 sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
#     for (f in c("matrix.mtx", "barcodes.tsv", "features.tsv")) {
#       R.utils::gzip(file.path(dir, f), overwrite = TRUE)
#     }
#   }
#   mapping <- data.frame(Barcode = barcodes, Original_GSM = original_gsm, Age = d1$Age[match(original_gsm, d1$GSM)],
#                         GSM = ifelse(original_gsm %in% artificial_gsm_5, "GSM000005", ifelse(original_gsm %in% artificial_gsm_6, "GSM000006", NA))
#   )
#   write.csv(mapping, file.path(out_path, gse, paste0(gse, "_synthetic_mapping.csv")), row.names = FALSE)
# }





# ============================================================
# h5 / tar / table / h5ad / rds (2026 Oct 9)
# processing methods were taken from
# code/261003_archive/analysis/1_dataset_curation/5_create_seurat_object.R
# output is the same as get_bfm_per_gsm (out_path/GSM/barcodes, features, matrix)
# ============================================================

.status_csv <- "data/original_data/1_dataset_curation/curated_GSE_GSM/single_paired_info_with_status.csv"
.done_status <- c("scRecounter_success", "Downloaded", "Already_exists")

.is_done <- function(df, gsm) {
  isTRUE(any(df$DL_status[!is.na(df$GSM) & df$GSM == gsm] %in% .done_status))
}

.set_status <- function(df, gsm, status) {
  df$DL_status[!is.na(df$GSM) & df$GSM == gsm] <- status
  write.csv(df, .status_csv, row.names = F)
  df
}

# Decompress *.gz next to the original file (rds.gz / h5ad.gz cannot be read directly)
.gunzip_keep <- function(file) {
  if (!grepl("\\.gz$", file)) return(file)
  dst <- sub("\\.gz$", "", file)
  if (!file.exists(dst)) R.utils::gunzip(file, destname = dst, remove = FALSE)
  dst
}

# Download one GSE-level supplementary file to out_path/GSE and return its path
get_gse_file <- function(gse, out_path, filename) {
  dest_dir <- .gse_prepare_quiet(gse, out_path, filename, NULL)
  file.path(dest_dir, filename)
}

.gsm_supp_files <- function(gsm) {
  files <- suppressMessages(GEOquery::getGEOSuppFiles(
    gsm, fetch_files = FALSE, makeDirectory = FALSE
  ))
  if (is.null(files) || !nrow(files)) stop("No supplementary files")
  files
}

# Pick one file by extension (+ pattern). If several remain, "filtered" (or "raw") is preferred
.pick_file <- function(fnames, ext, pattern = NULL, prefer = c("filtered", "raw")) {
  prefer <- match.arg(prefer)
  i <- grep(ext, fnames, ignore.case = TRUE)
  if (!is.null(pattern)) i <- i[grepl(pattern, fnames[i])]
  if (length(i) > 1) {
    j <- if (prefer == "filtered") {
      i[grepl("filtered", fnames[i], ignore.case = TRUE) &
          !grepl("unfiltered", fnames[i], ignore.case = TRUE)]
    } else {
      i[grepl("raw|unfiltered", fnames[i], ignore.case = TRUE)]
    }
    if (length(j)) i <- j
  }
  if (length(i) != 1) {
    stop("Missing or duplicate file: ", paste(basename(fnames[i]), collapse = ", "))
  }
  i
}

.download_to <- function(url, dir) {
  destfile <- file.path(dir, basename(url))
  result <- download.file(url, destfile = destfile, mode = "wb", quiet = TRUE)
  if (result != 0 || !isTRUE(file.info(destfile)$size > 0)) {
    stop("Download failed: ", basename(url))
  }
  destfile
}

# Write a count matrix (genes x cells) for one GSM
.export_counts <- function(gsm, out_path, m, gene_ids = rownames(m),
                           gene_names = rownames(m)) {
  if (!ncol(m)) stop("No cells assigned")
  .gse_export(gsm, out_path, function(dir) {
    m <- methods::as(m, "CsparseMatrix")
    Matrix::writeMM(m, file.path(dir, "matrix.mtx"))
    writeLines(colnames(m), file.path(dir, "barcodes.tsv"))
    write.table(
      cbind(gene_ids, gene_names, "Gene Expression"),
      file.path(dir, "features.tsv"),
      sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
    )
  })
}

# Copy barcodes / features / matrix found in a directory tree (e.g. untarred files)
.export_bfm_files <- function(gsm, out_path, b, f, m) {
  copy_plain <- function(src, dst) {
    if (grepl("\\.gz$", src)) {
      R.utils::gunzip(src, destname = dst, remove = FALSE, overwrite = TRUE)
    } else if (!file.copy(src, dst, overwrite = TRUE)) {
      stop("Cannot copy: ", src)
    }
  }
  .gse_export(gsm, out_path, function(dir) {
    copy_plain(b, file.path(dir, "barcodes.tsv"))
    copy_plain(f, file.path(dir, "features.tsv"))
    copy_plain(m, file.path(dir, "matrix.mtx"))
  })
}


## readers ------------------------------------------------------

# 10X h5 (cellranger v2 and v3). Only "Gene Expression" is kept for multiome
read_10x_h5 <- function(file, gene_expression_only = TRUE) {
  ls <- rhdf5::h5ls(file)
  g <- unique(ls$group[ls$name == "indptr"])
  if (length(g) != 1) stop("Not a 10X h5: ", basename(file))
  rd <- function(x) as.vector(rhdf5::h5read(file, paste0(g, "/", x)))
  
  m <- Matrix::sparseMatrix(
    i = rd("indices") + 1L, p = rd("indptr"), x = as.numeric(rd("data")),
    dims = rd("shape")
  )
  
  if (any(ls$group == paste0(g, "/features"))) {
    ids <- rd("features/id")
    nms <- rd("features/name")
    type <- if (any(ls$group == paste0(g, "/features") & ls$name == "feature_type")) {
      rd("features/feature_type")
    } else {
      rep("Gene Expression", length(ids))
    }
  } else {
    ids <- rd("genes")
    nms <- rd("gene_names")
    type <- rep("Gene Expression", length(ids))
  }
  
  colnames(m) <- rd("barcodes")
  rownames(m) <- ids
  
  if (gene_expression_only) {
    keep <- type == "Gene Expression"
    m <- m[keep, , drop = FALSE]
    ids <- ids[keep]
    nms <- nms[keep]
  }
  
  list(m = m, ids = ids, names = nms)
}

# AnnData h5ad. layers/counts > raw/X > X
read_h5ad_counts <- function(file, layer = NULL) {
  file <- .gunzip_keep(file)
  ls <- rhdf5::h5ls(file)
  paths <- sub("^//", "/", paste0(ls$group, "/", ls$name))
  
  if (!is.null(layer)) {
    xpath <- paste0("/layers/", layer)
  } else if ("/layers/counts" %in% paths) {
    xpath <- "/layers/counts"
  } else if ("/raw/X" %in% paths) {
    xpath <- "/raw/X"
  } else {
    xpath <- "/X"
  }
  var_grp <- if (xpath == "/raw/X") "/raw/var" else "/var"
  message("reading ", xpath)
  
  index <- function(grp) {
    att <- rhdf5::h5readAttributes(file, grp)
    if (!is.null(att[["_index"]])) {
      return(as.character(rhdf5::h5read(file, paste0(grp, "/", att[["_index"]]))))
    }
    x <- rhdf5::h5read(file, grp)
    if (is.data.frame(x) && "index" %in% names(x)) return(as.character(x$index))
    stop("Cannot read index: ", grp)
  }
  cells <- index("/obs")
  genes <- index(var_grp)
  
  if (any(ls$group == xpath)) {
    # sparse (csr: cells x genes, csc: genes x cells as stored)
    att <- rhdf5::h5readAttributes(file, xpath)
    enc <- c(att[["encoding-type"]], att[["h5sparse_format"]])[1]
    if (is.null(enc)) stop("Unknown sparse encoding: ", xpath)
    rd <- function(x) as.vector(rhdf5::h5read(file, paste0(xpath, "/", x)))
    i <- rd("indices") + 1L
    p <- rd("indptr")
    x <- as.numeric(rd("data"))
    if (grepl("csr", enc)) {
      m <- Matrix::sparseMatrix(i = i, p = p, x = x, dims = c(length(genes), length(cells)))
    } else if (grepl("csc", enc)) {
      m <- Matrix::t(Matrix::sparseMatrix(i = i, p = p, x = x, dims = c(length(cells), length(genes))))
    } else {
      stop("Unknown sparse encoding: ", enc)
    }
  } else {
    # dense (rhdf5 returns genes x cells)
    m <- Matrix::Matrix(rhdf5::h5read(file, xpath), sparse = TRUE)
  }
  
  dimnames(m) <- list(genes, cells)
  m
}

# csv / tsv / txt (genes x cells). transpose = NULL: cells x genes is detected by marker genes in colnames
read_table_counts <- function(file, transpose = NULL, select = NULL) {
  d <- data.table::fread(file, select = select, data.table = FALSE)
  genes <- as.character(d[[1]])
  d <- d[, -1, drop = FALSE]
  
  num <- vapply(d, is.numeric, logical(1))
  if (!all(num)) {
    message("non-numeric columns removed: ", paste(names(d)[!num], collapse = ", "))
    d <- d[, num, drop = FALSE]
  }
  x <- as.matrix(d)
  rownames(x) <- genes
  rm(d)
  
  if (is.null(transpose)) {
    transpose <- any(c("Xkr4", "Gapdh", "Actb", "Malat1", "Snap25") %in% colnames(x))
  }
  if (transpose) x <- t(x)
  
  # duplicated genes are summed (same as 261003_archive)
  if (anyDuplicated(rownames(x))) x <- rowsum(x, rownames(x), reorder = FALSE)
  
  Matrix::Matrix(x, sparse = TRUE)
}

# Seurat / SingleCellExperiment / matrix in .rds
read_rds_object <- function(file) {
  obj <- readRDS(.gunzip_keep(file))
  # old Seurat objects (e.g. v3, no "images" slot) fail in obj[[assay]] without update
  # (class() is compared instead of inherits() so that classes of missing packages, e.g. monocle3 cds, are not loaded)
  if (identical(as.vector(class(obj)), "Seurat")) obj <- suppressWarnings(suppressMessages(SeuratObject::UpdateSeuratObject(obj)))
  obj
}

object_counts <- function(obj, assay = "RNA") {
  if (inherits(obj, "Seurat")) {
    a <- obj[[assay]]
    if (inherits(a, "Assay5") && length(SeuratObject::Layers(a, search = "counts")) > 1) {
      a <- SeuratObject::JoinLayers(a)
    }
    m <- tryCatch(
      SeuratObject::LayerData(a, layer = "counts"),
      error = function(e) SeuratObject::GetAssayData(a, slot = "counts")
    )
  } else if (inherits(obj, "SummarizedExperiment")) {
    m <- SummarizedExperiment::assay(obj, "counts")
  } else if (inherits(obj, "Matrix") || is.matrix(obj) || is.data.frame(obj)) {
    m <- obj
  } else {
    stop("Unsupported object: ", class(obj)[1])
  }
  if (is.data.frame(m)) m <- as.matrix(m)
  methods::as(m, "CsparseMatrix")
}

object_meta <- function(obj) {
  if (inherits(obj, "Seurat")) return(obj@meta.data)
  if (inherits(obj, "SummarizedExperiment")) {
    return(as.data.frame(SummarizedExperiment::colData(obj)))
  }
  stop("No metadata in: ", class(obj)[1])
}

# Combine matrices with different genes (missing genes are 0)
.cbind_union <- function(ms) {
  genes <- unique(unlist(lapply(ms, rownames)))
  ms <- lapply(ms, function(m) {
    if (identical(rownames(m), genes)) return(m)
    s <- Matrix::summary(m)
    Matrix::sparseMatrix(
      i = match(rownames(m), genes)[s$i], j = s$j, x = s$x,
      dims = c(length(genes), ncol(m)), dimnames = list(genes, colnames(m))
    )
  })
  m <- do.call(cbind, ms)
  colnames(m) <- make.unique(colnames(m))
  m
}


## GSM level ----------------------------------------------------

# common loop for h5 / tar / table at GSM level
.per_gsm <- function(gsms, df, out_path, skip_quiet, fun) {
  for (gsm in unique(gsms)) {
    if (.is_done(df, gsm)) {
      if (!skip_quiet) message(gsm, ": ", df$DL_status[df$GSM == gsm][1])
      next
    }
    if (.gse_complete(file.path(out_path, gsm))) {
      status <- .count_status(file.path(out_path, gsm))
      df <- .set_status(df, gsm, status)
      message(gsm, " -> ", status)
      next
    }
    
    tmp_dir <- tempfile(paste0(".", gsm, "_"), tmpdir = out_path)
    dir.create(tmp_dir)
    status <- tryCatch({
      files <- .gsm_supp_files(gsm)
      fun(gsm, files, tmp_dir)
    }, error = function(e) {
      message(gsm, ": ", conditionMessage(e))
      "Failed"
    }, finally = unlink(tmp_dir, recursive = TRUE))
    
    df <- .set_status(df, gsm, status)
    message(gsm, " -> ", status)
  }
  df
}

# .h5 at GSM level
# pattern: regex to choose the h5 file. If both raw and filtered h5 exist, raw is used (no barcode filtering)
get_h5_per_gsm <- function(gsms, df, out_path, pattern = NULL, skip_quiet = F) {
  .per_gsm(gsms, df, out_path, skip_quiet, function(gsm, files, tmp_dir) {
    i <- .pick_file(files$fname, "\\.h5$", pattern, prefer = "raw")
    h5 <- .download_to(files$url[i], tmp_dir)
    x <- read_10x_h5(h5)
    .export_counts(gsm, out_path, x$m, x$ids, x$names)
  })
}

# .tar(.gz) at GSM level: barcodes / features (genes) / matrix.mtx or .h5 inside
get_tar_per_gsm <- function(gsms, df, out_path, pattern = NULL, min_umi = 0, skip_quiet = F) {
  .per_gsm(gsms, df, out_path, skip_quiet, function(gsm, files, tmp_dir) {
    i <- .pick_file(files$fname, "\\.(tar|tar\\.gz|tgz)$", pattern)
    tarfile <- .download_to(files$url[i], tmp_dir)
    exdir <- file.path(tmp_dir, "untar")
    utils::untar(tarfile, exdir = exdir)
    paths <- list.files(exdir, recursive = TRUE, full.names = TRUE)
    paths <- paths[!grepl("(^|/)\\._", paths)]   # macOS resource files
    
    mtx <- paths[grepl("matrix\\.mtx(\\.gz)?$", basename(paths))]
    if (length(mtx)) {
      dirs <- unique(dirname(mtx))
      if (length(dirs) > 1) {
        j <- dirs[grepl("filtered", dirs) & !grepl("unfiltered", dirs)]
        if (length(j)) dirs <- j
      }
      if (length(dirs) != 1) stop("Several matrix folders: ", paste(basename(dirs), collapse = ", "))
      in_dir <- paths[dirname(paths) == dirs]
      pick <- function(re) {
        k <- in_dir[grepl(re, basename(in_dir))]
        if (length(k) != 1) stop("Missing or duplicate file in tar: ", re)
        k
      }
      return(.export_bfm_files(
        gsm, out_path,
        pick("barcodes\\.tsv(\\.gz)?$"),
        pick("(features|genes)\\.tsv(\\.gz)?$"),
        pick("matrix\\.mtx(\\.gz)?$")
      ))
    }
    
    h5 <- paths[grepl("\\.h5$", paths)]
    if (length(h5)) {
      h5 <- h5[.pick_file(h5, "\\.h5$")]
      x <- read_10x_h5(h5)
      keep <- Matrix::colSums(x$m) > min_umi
      return(.export_counts(gsm, out_path, x$m[, keep, drop = FALSE], x$ids, x$names))
    }
    
    stop("No matrix.mtx or h5 in tar: ", paste(head(basename(paths)), collapse = ", "))
  })
}

# csv / tsv / txt at GSM level. Several files (e.g. split by cluster) are combined
get_table_per_gsm <- function(gsms, df, out_path, pattern = NULL, transpose = NULL, skip_quiet = F) {
  .per_gsm(gsms, df, out_path, skip_quiet, function(gsm, files, tmp_dir) {
    i <- grep("\\.(csv|tsv|txt|tab)(\\.gz)?$", files$fname, ignore.case = TRUE)
    if (is.null(pattern)) {
      i <- i[!grepl("barcode|feature|genes\\.|meta", files$fname[i], ignore.case = TRUE)]
    } else {
      i <- i[grepl(pattern, files$fname[i])]
    }
    if (!length(i)) stop("No count table")
    
    ms <- lapply(i, function(k) {
      read_table_counts(.download_to(files$url[k], tmp_dir), transpose = transpose)
    })
    m <- if (length(ms) == 1) ms[[1]] else .cbind_union(ms)
    .export_counts(gsm, out_path, m)
  })
}


## GSE level ----------------------------------------------------

# Export cells of one GSE-level matrix (genes x cells) to each GSM
# cell_gsm: GSM ID per column of m (NA = not used)
split_counts_by_gsm <- function(df, out_path, m, cell_gsm,
                                gene_ids = rownames(m), gene_names = rownames(m)) {
  stopifnot(length(cell_gsm) == ncol(m))
  print(table(cell_gsm, useNA = "ifany"))
  
  for (gsm in sort(unique(cell_gsm[!is.na(cell_gsm)]))) {
    if (.is_done(df, gsm)) {
      message(gsm, ": ", df$DL_status[df$GSM == gsm][1])
      next
    }
    status <- tryCatch(
      .export_counts(gsm, out_path, m[, which(cell_gsm == gsm), drop = FALSE], gene_ids, gene_names),
      error = function(e) {
        message(gsm, ": ", conditionMessage(e))
        "Failed"
      }
    )
    df <- .set_status(df, gsm, status)
    message(gsm, " -> ", status)
  }
  df
}

# GSE-level count table split by GSM, reading only the columns of each GSM (for large tables)
# cell_to_gsm: function(cell names) -> GSM ID (NA = not used)
split_table_by_gsm <- function(df, out_path, file, cell_to_gsm) {
  cells <- names(data.table::fread(file, nrows = 10))[-1]
  cell_gsm <- cell_to_gsm(cells)
  print(table(cell_gsm, useNA = "ifany"))
  
  for (gsm in sort(unique(cell_gsm[!is.na(cell_gsm)]))) {
    if (.is_done(df, gsm)) {
      message(gsm, ": ", df$DL_status[df$GSM == gsm][1])
      next
    }
    status <- tryCatch({
      m <- read_table_counts(file, transpose = FALSE, select = c(1L, which(cell_gsm == gsm) + 1L))
      .export_counts(gsm, out_path, m)
    }, error = function(e) {
      message(gsm, ": ", conditionMessage(e))
      "Failed"
    })
    df <- .set_status(df, gsm, status)
    message(gsm, " -> ", status)
  }
  df
}

# cell name -> GSM by the sample prefix of cell names
# key_to_gsm: named vector c(prefix = GSM), key_fun: function(cell names) -> prefix
cells_to_gsm <- function(cells, key_to_gsm, key_fun) {
  unname(key_to_gsm[key_fun(cells)])
}

# Mark only the given GSMs as Unknown_correspondence_between_GSM_and_cellbarcode
unknown_correspondence_gsm <- function(gsms, df) {
  df$DL_status[!is.na(df$GSM) & df$GSM %in% gsms] <- "Unknown_correspondence_between_GSM_and_cellbarcode"
  write.csv(df, .status_csv, row.names = F)
  df
}

# Mark GSMs without usable raw count data (normalized only, DE tables only, ATAC only, ...) as No_count_data_available
no_count_data_gsm <- function(gsms, df) {
  df$DL_status[!is.na(df$GSM) & df$GSM %in% gsms] <- "No_count_data_available"
  write.csv(df, .status_csv, row.names = F)
  df
}

# GSE-level barcodes / features / matrix (header = TRUE for R write.csv style files: "","x")
read_bfm_counts <- function(barcodes, features, matrix, header = FALSE) {
  b <- data.table::fread(barcodes, header = header, data.table = FALSE)
  f <- data.table::fread(features, header = header, data.table = FALSE)
  m <- methods::as(Matrix::readMM(matrix), "CsparseMatrix")
  
  b <- as.character(b[[ncol(b)]])
  ids <- as.character(f[[if (header) ncol(f) else 1]])
  nms <- as.character(f[[if (header) ncol(f) else min(2, ncol(f))]])
  stopifnot(nrow(m) == length(ids), ncol(m) == length(b))
  
  dimnames(m) <- list(ids, b)
  list(m = m, ids = ids, names = nms)
}

# GSE-level h5 per sample. file_to_gsm: c(filename = GSM)
get_h5_per_gse_file <- function(gse, df, out_path, file_to_gsm, min_umi = 0) {
  for (f in names(file_to_gsm)) {
    gsm <- unname(file_to_gsm[f])
    if (.is_done(df, gsm)) {
      message(gsm, ": ", df$DL_status[df$GSM == gsm][1])
      next
    }
    status <- tryCatch({
      x <- read_10x_h5(get_gse_file(gse, out_path, f))
      keep <- Matrix::colSums(x$m) > min_umi
      .export_counts(gsm, out_path, x$m[, keep, drop = FALSE], x$ids, x$names)
    }, error = function(e) {
      message(gsm, ": ", conditionMessage(e))
      "Failed"
    })
    df <- .set_status(df, gsm, status)
    message(gsm, " -> ", status)
  }
  df
}
