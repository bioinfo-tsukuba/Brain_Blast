

etract_GSM_information <- function(k, df2) {
  gsm_url <- paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", k)
  
  Sys.sleep(5) # be respectful
  gsm.summary <- GET(gsm_url, timeout(30)) %>% content("text", encoding = "UTF-8")
  
  # extract sample name
  body <- position(gsm.summary, "Title", "Sample type")
  Sample <- position(body, 'justify\">', '</td>\n</tr>')
  
  # extract tissue information
  body <- position(gsm.summary, "Source name", "Organism")
  Tissue <- position(body, 'justify\">', "<br>")
  
  # extract characteristic information
  body <- position(gsm.summary, "Characteristics", "Extracted molecule")
  Char <- gsub("<br>", "; ", position(body, 'justify\">', '<br></td>\n</tr>'))
  
  # extract RNA
  body <- position(gsm.summary, "Extracted molecule", "Extraction protocol")
  RNA <- position(body, "</td>\n<td>", "</td>\n</tr>")
  
  # extract preparation information
  body <- position(gsm.summary, "Extraction protocol", "Library strategy")
  Prep <- gsub("<br>", " ", position(body, 'justify\">', "<br></td>"))
  
  sub.df <- data.frame(Tissue = Tissue,
                       SampleName = Sample,
                       Characteristic = Char,
                       RNA = RNA,
                       Preparation = Prep)
  
  return(sub.df)
}


etract_GEO_information <- function(gds_url, connection.timeout = 30) {
  Sys.sleep(5) # be respectful
  geo.summary <- GET(gds_url, config = list(timeout(30), connecttimeout = connection.timeout)) %>% content("text", encoding = "UTF-8")
  
  # extract title text
  Title <- position(geo.summary, "<title>", " -  - GEO DataSets - NCBI")
  
  # extract summary text
  Summary <- position(geo.summary, "supplied) ", "Organism: ")
  Summary <- position(Summary, substr(Summary, 1, 10), "<", add.start = F)
  
  acc_ID <- gregexpr('Accession: GSE', geo.summary)[[1]][1] + nchar('Accession: GSE')
  acc_ID <- paste0("GSE", gsub("[^0-9]", "", substr(geo.summary, acc_ID, acc_ID + 10)))
  
  acc_url = paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", acc_ID)
  
  Sys.sleep(5) # be respectful
  gse.summary <- GET(acc_url, timeout(30)) %>% httr::content("text", encoding = "UTF-8")
  
  # extract publication status
  body <- position(gse.summary, "Public on ", "Title")
  Status <- strsplit(body, "</td>")[[1]][1]
  
  # extract Organims information
  body <- position(gse.summary, 'geoaxema_organismus)\">', "Experiment type")
  Organism <- strsplit(body, "</a>")[[1]][1]
  
  # extract overall design information
  body <- position(gse.summary, "Overall design", "Contributor")
  Design <- position(body, 'justify\">', '<br></td>')
  
  # extract first author
  body <- position(gse.summary, 'Contributor\\(s\\)', "\\[Author\\]")
  Author <- strsplit(body, "term=")[[1]][2]
  
  # extract sample information
  gsm_pos <- gregexpr("acc=GSM", gse.summary)[[1]][1]
  gsm_id <- as.numeric(gsub("[^0-9]", "", substr(gse.summary, gsm_pos, gsm_pos + 20)))
  
  df <- data_frame(GSE = acc_ID,
                   GSM = paste0("GSM", gsm_id),
                   Title = Title,
                   Reference = paste0(Author, " et al., ", strsplit(Status, ", ")[[1]][2]),
                   Organism = Organism,
                   Summary = Summary,
                   Design = Design,
                   DatasetsNum = length(gsm_id))
  
  return(df)
}

check_generated_term <- function(and_terms, or_terms, organisms, from_year, to_year, max_ID) {
  if (is.list(or_terms)) {
    or_terms <- unlist(lapply(or_terms, function(x) {
      paste0("(", paste(x, collapse = "+OR+"), ")")
    }))
    or_terms <- paste(or_terms, collapse = "+AND+")
  }
  
  term <- paste(c(and_terms, 
                  or_terms, 
                  paste0("%22", organism, "%22[Organism]"),
                  paste0(from_year, "[PDAT]:", to_year, "[PDAT]")),
                collapse = "+AND+")
  term <- paste0(term, "&retmax=", max_ID)
  
  return(term)
}

collect_scRNA_seq_data_information <- function(and_terms = c("cortex", "single"),
                                               or_terms = list(c("sequencing", "transcriptome")),
                                               from_year = "2020",
                                               to_year = "3000",
                                               max_ID = 5000,
                                               organism = "Mus+musculus") {
  term <- check_generated_term(and_terms, or_terms, organisms, from_year, to_year, max_ID)
  base_url <- paste0('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=',
                     term)
  
  txt <- GET(base_url, timeout(30)) %>% httr::content("text")
  
  count <- as.numeric(strsplit(strsplit(txt, "<Count>")[[1]][2], "</Count>")[[1]][1])
  id <- unlist(lapply(strsplit(strsplit(txt, "<Id>")[[1]][2 : (count + 1)], "</Id>\n"), function(x) x[1]))
  
  starti <- 1
  df <- NULL
  
  for (i in id) {
    cat("processing...", starti, " / ", length(id), "\n")
    
    ID <- i
    gds_url <- paste0("https://www.ncbi.nlm.nih.gov/gds/?term=", ID)
    
    # Wrap the scraping in tryCatch to catch timeouts or other errors
    tmp <- tryCatch({
      d <- etract_GEO_information(gds_url)
      sub.df <- etract_GSM_information(d$GSM, d)
      cbind.data.frame(d, sub.df)
    }, error = function(e) {
      message("Error for ID: ", ID, " - ", e)
      failed_ids <<- c(failed_ids, ID)
      NULL  # Return NULL if an error occurs
    })
    
    # Only rbind if tmp is not NULL (i.e., no error occurred)
    if (!is.null(tmp)) {
      if (starti == 1 && is.null(df)) {
        df <- tmp
      } else {
        df <- rbind.data.frame(df, tmp)
      }
      
      starti <- starti + 1
    }
  }
  
  return(df)
}


recuration <- function(failed_ids, connection.timeout = 3600) {
  
  id <- failed_ids
  failed_ids <<- c()
  starti <- 1
  df <- NULL
  
  for (i in id) {
    cat("processing...", starti, " / ", length(id), "\n")
    
    ID <- i
    gds_url <- paste0("https://www.ncbi.nlm.nih.gov/gds/?term=", ID)
    
    # Wrap the scraping in tryCatch to catch timeouts or other errors
    tmp <- tryCatch({
      d <- etract_GEO_information(gds_url, connection.timeout = connection.timeout)
      sub.df <- etract_GSM_information(d$GSM, d)
      cbind.data.frame(d, sub.df)
    }, error = function(e) {
      message("Error for ID: ", ID, " - ", e)
      failed_ids <<- c(failed_ids, ID)
      NULL  # Return NULL if an error occurs
    })
    
    # Only rbind if tmp is not NULL (i.e., no error occurred)
    if (!is.null(tmp)) {
      if (starti == 1 && is.null(df)) {
        df <- tmp
      } else {
        df <- rbind.data.frame(df, tmp)
      }
      
      starti <- starti + 1
    }
  }
  
  return(df)
}


position <- function(txt, start, end, add.start = T) {
  if (add.start) {
    t <- nchar(start)
  } else {
    t <- 0
  }
  
  if (grepl("\\(", start)) {
    start <- gsub("\\(", "\\\\(", start)
  }
  if (grepl("\\)", start)) {
    start <- gsub("\\)", "\\\\)", start)
  }
  
  # extract sample name
  start_pos <- gregexpr(start, txt)[[1]][1] + t
  end_pos <- gregexpr(end, txt)[[1]][1] - 1
  
  if (end_pos < 0) {
    end_pos <- start_pos + 1000
  }
  
  if (start_pos > 0) {
    body <- substr(txt, start_pos, end_pos)
  } else {
    body <- "NA"
  }
  
  return(body)
}



# Define a function to detect scRNA-seq or snRNA-seq and the protocol used
detect_sequencing_protocol_v2 <- function(...) {
  keywords <- list(
    `scRNA-seq` = c('single-cell rna sequencing', 'scrna-seq', 'single cell', 'single cells', 'scrna sequencing', 'sc-rna', 'scrna', 'single-cell', 'single-cells'),
    `snRNA-seq` = c('single-nucleus rna sequencing', 'snrna-seq', 'single nucleus', 'single nuclei', 'snrna sequencing', 'sn-rna', 'snrna', 'single-nucleus', 'single-nuclei')
  )
  
  protocols_keywords <- list(
    `10X Genomics` = c('10x', 'chromium', 'genomics'),
    `ATAC-seq` = c('atac-seq', 'atac'),
    `Smart-seq` = c('smart-seq', 'smart', 'smartseq'),
    `Ribo-seq` = c('ribo-seq', 'ribo'),
    `Drop-seq` = c('drop-seq', 'drop')
  )
  
  combined_text <- tolower(paste(...))
  
  # Detect sequencing type
  seq_type <- 'NA'
  for (key in names(keywords)) {
    if (any(sapply(keywords[[key]], function(kw) str_detect(combined_text, kw)))) {
      seq_type <- key
      break
    }
  }
  
  # Detect protocol used
  protocol_used <- 'NA'
  for (protocol in names(protocols_keywords)) {
    if (any(sapply(protocols_keywords[[protocol]], function(kw) str_detect(combined_text, kw)))) {
      protocol_used <- protocol
      break
    }
  }
  
  return(c(Sequencing_Type = seq_type, Protocol = protocol_used))
}


obtain_sub_datasets <- function(data) {
  result <- NULL
  url <- data$URL
  
  for (i in 1 : length(url)) {
    Sys.sleep(2) # be respectful
    gse.summary <- GET(url[i], timeout(30)) %>% content("text", encoding = "UTF-8")
    
    # extract sample information
    gsm_pos <- gregexpr("acc=GSM", gse.summary)[[1]]
    gsm_id <- as.numeric(gsub("[^0-9]", "", 
                              lapply(gsm_pos, 
                                     function(x) substr(gse.summary, x, x + 20))))
    
    pb <- progress_bar$new(total = length(gsm_id),
                           format = "[:bar] :percent :elapsed",
                           clear = TRUE)
    
    for (k in 1 : length(gsm_id)) {
      pb$tick()
      Sys.sleep(5) # be respectful
      sub.df <- try_GSM(gsm_id[k], data[i, ])
      
      if (k == 1 & i == 1) {
        result <- sub.df
      } else {
        result <- rbind.data.frame(result, sub.df)
      }
    }
  }
  
  return(result)
}



attach_brief_seq_method_info <- function(df) {
  
  # evaluate if each dataset is about sc/snRNA-seq and its preparation protocol
  new_df <- df
  results <- pmap(
    list(new_df$Summary, new_df$Design, new_df$Preparation),
    detect_sequencing_protocol_v2
  )
  
  results <- do.call(rbind.data.frame, results)
  colnames(results) <- c("seq", "type")
  
  l <- cbind.data.frame(df, results)
  
  return(l)
}






