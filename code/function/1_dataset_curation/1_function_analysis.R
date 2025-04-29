`%||%` <- function(a, b) if (is.null(a)) b else a

get_GSE_information <- function(GSE_url, 
                                timeouts = c(30, 300, 3600)) {
  
  GSE <- strsplit(GSE_url, "acc=")[[1]][2]
  
  for (timeout_sec in timeouts) {
    GSE_summary <- tryCatch({
      
      Sys.sleep(5) # be respectful
      GSE_summary <- httr::GET(GSE_url, timeout(timeout_sec)) %>% httr::content("text", encoding = "UTF-8")
      
      break
    }, error = function(e) {
      return(NULL)  # Return NULL if an error occurs
    })
  }
  
  if (!is.null(GSE_summary)) {
    # extract publication status
    body <- position(GSE_summary, "Public on ", "Title"); Status <- strsplit(body, "</td>")[[1]][1]
    
    # extract first author
    body <- position(GSE_summary, 'Public on ', "\\[Author\\]"); Author <- strsplit(body, "term=")[[1]][2]
    
    # extract Organims information
    body <- position(GSE_summary, 'geoaxema_organismus)\">', "Experiment type"); Organism <- strsplit(body, "</a>")[[1]][1]
    
    # extract Summary information
    body <- position(GSE_summary, 'Summary</td>', "Overall design"); Overall_summary <- position(body, 'justify\">', "<br></td>")
    
    # extract overall design information
    body <- position(GSE_summary, "Overall design", "Contributor"); Overall_design <- position(body, 'justify\">', '<br></td>')
    
    # extract study title
    Study_title <- position(position(GSE_summary, "Title</td>", "Organism"), 'justify\">', "</td>")
    
    # extract GSMs
    body <- position(GSE_summary, 'Samples (', "Relations")
    GSMs <- unlist(strsplit(body, 'acc='))[-1]
    GSMs <- paste(unlist(lapply(strsplit(GSMs, '\"'), function(x) x[1])), collapse = ";")
    
    if (grepl("pubmed_id", GSE_summary)) {
      Study_link <- position(position(GSE_summary, "Citation(s)", "Submission date"), 'id=\"', '\"><a')
      Study_link <- paste0("https://pubmed.ncbi.nlm.nih.gov/", Study_link, "/")
    } else {
      Study_link <- ""
    }
    
    GSE_summary_df <- data.frame(GSE = GSE,
                                 GSM = GSMs,
                                 GSE_link = GSE_url,
                                 Study_title = Study_title,
                                 Study_link = Study_link,
                                 Organism = Organism,
                                 Dataset_citation = paste0(Author, ", et al., ", Status),
                                 Overall_summary = Overall_summary,
                                 Overall_design = Overall_design)
    
  } else {
    GSE_summary_df <- data.frame(GSE = GSE,
                                 GSM = "",
                                 GSE_link = "",
                                 Study_title = "",
                                 Study_link = "",
                                 Organism = "",
                                 Dataset_citation = "",
                                 Overall_summary = "",
                                 Overall_design = "")
  }
  
  return(GSE_summary_df)
}


get_GSM_information <- function(GSE_summary_df) {
  GSM_description_list <- c()
  
  GSE <- GSE_summary_df$GSE
  
  GSM_description_df <- tryCatch({
    suppressMessages(
      GSM_description <- getGEO(GSE, GSEMatrix = FALSE) # if you choose TRUE, here sequencing data will be downloaded
    )
    
    GSM_description <- lapply(GSM_description@gsms, function(x) lapply(x@header, function(y) paste(y, collapse = " ")))
    GSM_description_list <- c(GSM_description_list, GSM_description)
    
    GSM_ID <- unique(unlist(lapply(GSM_description_list, names)))
    dummy_list <- rep("", length(GSM_ID))
    names(dummy_list) <- GSM_ID
    
    GSM_description_df <- do.call(cbind.data.frame, lapply(GSM_description_list, function(x) {
      descriptions <- unlist(x)
      
      dummy_list[names(x)] <- descriptions
      return(dummy_list)
    }))
    
    as.data.frame(t(GSM_description_df))
    
  }, error = function(e) {
    get_GSM_information_manually(GSE_summary_df)
  })
  
  if (!is.null(GSM_description_df)) {
    
    
    GSE_summary_df <- GSE_summary_df[rep(1, nrow(GSM_description_df)), ]
    
    GSE_summary_df$GSM <- GSM_description_df$geo_accession
    GSE_summary_df$Characteristics <- GSM_description_df$characteristics_ch1 %||% ""
    GSE_summary_df$GSM_title <- GSM_description_df$title %||% ""
    GSE_summary_df$GSM_source <- GSM_description_df$source_name_ch1 %||% ""
    GSE_summary_df$Growth_protocol <- GSM_description_df$growth_protocol_ch1 %||% ""
    GSE_summary_df$Treatment_protocol <- GSM_description_df$treatment_protocol_ch1 %||% ""
    GSE_summary_df$Extract_protocol <- GSM_description_df$extract_protocol_ch1 %||% ""
    
    return(GSE_summary_df)
  } else {
    return(NULL)
  }
}

get_GSM_information_manually <- function(GSE_summary_df, timeouts = c(30, 300, 3600)) {
  GSM_description_list <- c()
  
  GSE <- GSE_summary_df$GSE
  GSMs <- strsplit(GSE_summary_df$GSM, ";")[[1]]
  
  for (GSM in GSMs) {
    GSM_url <- paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", GSM)
    for (timeout_sec in timeouts) {
      GSM_summary <- tryCatch({
        
        Sys.sleep(5) # be respectful
        GSM_summary <- httr::GET(GSM_url, timeout(timeout_sec)) %>% httr::content("text", encoding = "UTF-8")
        
        break
      }, error = function(e) {
        return(NULL)  # Return NULL if an error occurs
      })
    }
    
    GP <- ""
    EP <- ""
    TP <- ""
    
    if (!is.null(GSM_summary)) {
      # extract publication status
      body <- position(GSM_summary, "Characteristics")
      Characteristics <- gsub("<br>", " ", position(body, 'justify\">', "<br></td>"))
      
      # extract first author
      body <- position(GSM_summary, 'Title</td>', "Sample type")
      Title <- position(body, 'justify\">', "</td>")
      
      # extract Organims information
      body <- position(GSM_summary, 'Source name', "Organism")
      Source <- position(body, 'justify\">', "<br></td>")
      
      if (grepl("Growth protocol", GSM_summary)) {
        GP <- position(position(GSM_summary, "Growth protocol", "Library strategy"), 'justify\">', '<br></td>')
      }
      if (grepl("Treatment protocol", GSM_summary)) {
        TP <- position(position(GSM_summary, "Treatment protocol", "Library strategy"), 'justify\">', '<br></td>')
      }
      if (grepl("Extraction protocol", GSM_summary)) {
        EP <- position(position(GSM_summary, "Extraction protocol", "Library strategy"), 'justify\">', '<br></td>')
      }
      
      GSM_description_list[[GSM]] <- data.frame(
        geo_accession = GSM,
        title = Title,
        source_name_ch1 = Source,
        growth_protocol_ch1 = GP,
        treatment_protocol_ch1 = TP,
        extract_protocol_ch1 = EP
      )
    }
  }
  
  if (length(GSM_description_list) > 0) {
    return(do.call(rbind, GSM_description_list))
  } else {
    return(NULL)
  }
}


collect_scRNA_seq_data_information <- function(and_terms = c("cortex", "single"),
                                               or_terms = list(c("sequencing", "transcriptome")),
                                               from_year = "2020",
                                               to_year = "3000",
                                               max_ID = 5000,
                                               organism = "Mus+musculus",
                                               output_temp_path = "~/Projects/Brain_Blast/data/original_data/1_dataset_curation/temp_GSE",
                                               exclude_GSE_existed = T,
                                               GSE_IDs = NULL) {
  output_list <- list()
  
  if (is.null(GSE_IDs)) {
    term <- check_generated_term(and_terms, or_terms, organisms, from_year, to_year, max_ID)
    base_url <- paste0('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=',
                       term)
    
    txt <- httr::GET(base_url, timeout(30)) %>% httr::content("text")
    
    count <- as.numeric(strsplit(strsplit(txt, "<Count>")[[1]][2], "</Count>")[[1]][1])
    id <- unlist(lapply(strsplit(strsplit(txt, "<Id>")[[1]][2 : (count + 1)], "</Id>\n"), function(x) x[1]))
    
    # the unique ID (UID) for each GSE datasets starts from 200 and GSE ID
    # for example, UID for GSE100000 is 200100000
    GSE_IDs <- paste0("GSE", substr(id, 4, nchar(id))) # to get only digits after 200
  }
  
  count <- 1
  
  if (exclude_GSE_existed) {
    GSE_exists <- list.files(output_temp_path)
    GSE_exists <- unlist(lapply(strsplit(GSE_exists, ".csv"), function(x) x[1]))
    GSE_IDs <- GSE_IDs[!(GSE_IDs %in% GSE_exists)]
  }
  
  for (GSE_ID in GSE_IDs) {
    GSE_url <- paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", GSE_ID)
    
    cat("", count, "/", length(GSE_IDs), GSE_ID, "")
    GSE_summary_df <- get_GSE_information(GSE_url)
    
    if (GSE_summary_df$Organism == gsub("\\+", " ", organism)) {
      cat("GSM...")
      GSE_summary_df <- get_GSM_information(GSE_summary_df)
      output_list[[GSE_ID]] <- GSE_summary_df
      cat("done!\n")
    } else {
      cat("done\n")
    }
    write.csv(GSE_summary_df, paste0(output_temp_path, "/", GSE_ID, ".csv"), row.names = F)
    count <- count + 1
  }
  return(do.call(rbind, output_list))
}


position <- function(txt, start, end = NULL, add.start = T) {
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
  if (!is.null(end)) {
    end_pos <- gregexpr(end, txt)[[1]][1] - 1
  } else {
    end_pos <- -1
  }
  
  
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


