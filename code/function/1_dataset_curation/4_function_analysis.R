
DL_through_xml <- function(test_gse, convert_url) {
  output_dir <- "~/brain_blast/0_GSE_temp"
  f <- list.files(file.path(output_dir, test_gse), full.names = T)
  doc <- read_xml(f[grepl("xml", f)][1])
  paths <- xml_attr(xml_find_all(doc, ".//Item"), "path")
  
  ftp_base <- "https://ftp.ncbi.nlm.nih.gov"
  ftp_urls <- paste0(ftp_base, gsub(convert_url, "/geo", paths))
  
  # ファイル名
  file_names <- basename(paths)
  
  # ダウンロード
  max_retries <- 20  # 最大リトライ回数
  
  for (i in seq_along(ftp_urls)) {
    gsm <- strsplit(file_names[i], "_")[[1]][1]
    dest_file <- file.path(output_dir, test_gse, gsm)
    
    if (!dir.exists(dest_file)) {
      dir.create(dest_file, recursive = TRUE)
    }
    
    # ファイルの保存先
    file_path <- file.path(dest_file, file_names[i])
    
    # リトライ付きダウンロード
    success <- FALSE
    attempt <- 1
    
    while (!success && attempt <= max_retries) {
      cat(sprintf("Downloading (%d/%d): %s\n", attempt, max_retries, file_names[i]))
      tryCatch({
        download.file(ftp_urls[i], destfile = file_path, mode = "wb", quiet = TRUE)
        success <- TRUE
        cat("✅ Downloaded:", gsm, "\n")
      }, error = function(e) {
        cat("⚠️  Download failed on attempt", attempt, "for", gsm, "\n")
        attempt <<- attempt + 1
        if (attempt > max_retries) {
          cat("❌ Giving up on", gsm, "\n")
        } else {
          Sys.sleep(3)  # 少し待って再試行
        }
      })
    }
  }
}



