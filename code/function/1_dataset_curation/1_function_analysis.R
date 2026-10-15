collect_scRNA_seq_data_information <- function(or_terms = list(c("sequencing", "transcriptome")),
                                               from_year = "2020",
                                               to_year = "3000",
                                               max_ID = 5000,
                                               organism = "Mus+musculus",
                                               output_temp_path = "data/original_data/1_dataset_curation/temp_GSE",
                                               include_GSM_in_query = T,
                                               existed_GSE_GSM_file_path = "data/original_data/1_dataset_curation/curated_GSE_GSM/1_checked_GSE_GSM.csv",
                                               exclude_GSE_existed = T,
                                               GSE_IDs = NULL,
                                               remove_superseries = F) {
  output_list <- list()
  
  if (is.null(GSE_IDs)) {
    term <- check_generated_term(or_terms, organisms, from_year, to_year, max_ID, include_GSM_in_query)
    base_url <- paste0('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=',
                       term)
    
    txt <- httr::GET(base_url, timeout(30)) %>% httr::content("text")
    
    count <- as.numeric(strsplit(strsplit(txt, "<Count>")[[1]][2], "</Count>")[[1]][1])
    id <- unlist(lapply(strsplit(strsplit(txt, "<Id>")[[1]][2 : (count + 1)], "</Id>\n"), function(x) x[1]))
    
    # the unique ID (UID) for each GSE datasets starts from 200 and GSE ID
    # for example, UID for GSE100000 is 200100000
    id_prefix <- substr(id, 1, 2)
    GSE_IDs <- paste0("GSE", as.numeric(substr(id, 4, nchar(id)))) # to get only digits after 200
    GSE_IDs <- GSE_IDs[id_prefix == "20"]
  } else {
    include_GSM_in_query <- F
  }
  
  
  if (exclude_GSE_existed & file.exists(existed_GSE_GSM_file_path)) {
    curated_GSE <- read.csv(existed_GSE_GSM_file_path)
    GSE_exists <- unique(curated_GSE$GSE)
    GSE_IDs <- GSE_IDs[!(GSE_IDs %in% GSE_exists)]
  }
  
  
  if (include_GSM_in_query & file.exists(existed_GSE_GSM_file_path)) {
    GSM_IDs <- paste0("GSM", as.numeric(substr(id, 3, nchar(id)))) # to get only digits after 30
    GSM_IDs <- GSM_IDs[id_prefix == "30"]
    if (!exists("curated_GSE")) {
      curated_GSE <- read.csv(existed_GSE_GSM_file_path)
    }
    
    curated_GSM <- unique(unlist(lapply(strsplit(curated_GSE$GSM, ";"), unlist)))
    GSM_IDs <- setdiff(GSM_IDs, curated_GSM)
    
    GSE_of_GSMs <- c()
    for (GSM_ID in GSM_IDs) {
      print(GSM_ID)
      GSM_summary <- get_GSM_summary(GSM_ID)
      gse_txt <- position(GSM_summary, "GSE", "Relation", add.start = F)
      GSE_of_GSMs <- c(GSE_of_GSMs, strsplit(gse_txt, '\"')[[1]][1])
    }
    
    GSE_IDs <- unique(c(GSE_IDs, GSE_of_GSMs))
  }
  
  process_GSE(GSE_IDs, remove_superseries, output_temp_path, organism)
  
  return(do.call(rbind, output_list))
}




process_GSE <- function(GSE_IDs, remove_superseries = F, output_temp_path, organism = "Mus+musculus") {
  count <- 1
  for (GSE_ID in GSE_IDs) {
    GSE_url <- paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", GSE_ID)
    
    cat("", count, "/", length(GSE_IDs), GSE_ID, "")
    GSE_summary_df <- get_GSE_information(GSE_url, remove_superseries)
    
    if (grepl(gsub("\\+", " ", organism), GSE_summary_df$Organism)) {
      cat("GSM...")
      GSE_summary_df <- get_GSM_information(GSE_summary_df)
      output_list[[GSE_ID]] <- GSE_summary_df
      cat("done!\n")
    } else {
      cat("done\n")
    }
    
    if (GSE_summary_df$GSM != "") {
      write.csv(GSE_summary_df, paste0(output_temp_path, "/", GSE_ID, ".csv"), row.names = F)
    }
    count <- count + 1
  }
}


`%||%` <- function(a, b) if (is.null(a)) b else a


get_GSE_information <- function(GSE_url, 
                                remove_superseries = F,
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
  
  if (remove_superseries & grepl("This SuperSeries is composed of the following SubSeries", GSE_summary)) {
    GSE_summary <- NULL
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


get_GSM_summary <- function(GSM, timeouts = c(30, 300, 3600)) {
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
  
  return(GSM_summary)
}

get_GSM_information_manually <- function(GSE_summary_df) {
  GSM_description_list <- c()
  
  GSE <- GSE_summary_df$GSE
  GSMs <- strsplit(GSE_summary_df$GSM, ";")[[1]]
  
  for (GSM in GSMs) {
    GSM_summary <- get_GSM_summary(GSM, timeouts = c(30, 300, 3600))
    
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


check_generated_term <- function(or_terms, organisms, from_year, to_year, max_ID, include_GSM_in_query = T) {
  if (is.list(or_terms)) {
    or_terms <- unlist(lapply(or_terms, function(x) {
      paste0("(", paste(x, collapse = "+OR+"), ")")
    }))
    or_terms <- paste(or_terms, collapse = "+AND+")
  }
  
  if (include_GSM_in_query) {
    term <- paste(c(or_terms, 
                    paste0("%22", organism, "%22[Organism]"),
                    paste0(from_year, "[PDAT]:", to_year, "[PDAT]")),
                  collapse = "+AND+")
  } else {
    term <- paste(c(or_terms, 
                    paste0("%22", organism, "%22[Organism]+AND+(%22gse%22[Filter]+OR+%22gds%22[Filter])"),
                    paste0(from_year, "[PDAT]:", to_year, "[PDAT]")),
                  collapse = "+AND+")
  }
  
  term <- paste0(term, "&retmax=", max_ID)
  
  return(term)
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


collect_scRNA_seq_data_information_v2 <- function(and_terms, 
                                                  or_terms, 
                                                  from_year,
                                                  to_year, 
                                                  max_ID, 
                                                  organism,
                                                  include_GSM_in_query = T) {
  
  existed_GSE_GSM_file_path = "data/original_data/1_dataset_curation/curated_GSE_GSM/1_checked_GSE_GSM.csv"
  
  term <- check_generated_term(or_terms, organism, from_year, to_year, max_ID, include_GSM_in_query)
  base_url <- paste0('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=', term)
  
  txt <- httr::GET(base_url, timeout(30)) %>% httr::content("text")
  
  count <- as.numeric(strsplit(strsplit(txt, "<Count>")[[1]][2], "</Count>")[[1]][1])
  id <- unlist(lapply(strsplit(strsplit(txt, "<Id>")[[1]][2 : (count + 1)], "</Id>\n"), function(x) x[1]))
  
  # the unique ID (UID) for each GSE datasets starts from 200 and GSE ID
  # for example, UID for GSE100000 is 200100000
  id_prefix <- substr(id, 1, 2)
  GSE_IDs <- paste0("GSE", as.numeric(substr(id, 4, nchar(id)))) # to get only digits after 200
  GSE_IDs <- GSE_IDs[id_prefix == "20"]
  
  if (file.exists(existed_GSE_GSM_file_path)) {
    curated_GSE <- read.csv(existed_GSE_GSM_file_path)
    GSE_exists <- unique(curated_GSE$GSE)
    GSE_IDs <- GSE_IDs[!(GSE_IDs %in% GSE_exists)]
  }
  
  if (file.exists(existed_GSE_GSM_file_path)) {
    GSM_IDs <- paste0("GSM", as.numeric(substr(id, 3, nchar(id)))) # to get only digits after 30
    GSM_IDs <- GSM_IDs[id_prefix == "30"]
    
    curated_GSE <- read.csv(existed_GSE_GSM_file_path)
    curated_GSM <- unique(unlist(lapply(strsplit(curated_GSE$GSM, ";"), unlist)))
    GSM_IDs <- setdiff(GSM_IDs, curated_GSM)
    
    GSE_of_GSMs <- c()
    
    for (i in seq_along(GSM_IDs)) {
      GSM_ID <- GSM_IDs[i]
      message(i, "/", length(GSM_IDs), "  ", GSM_ID)
      
      url <- paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", GSM_ID, "&targ=self&form=text&view=full")
      res <- tryCatch(GET(url, timeout(30)), error = function(e) NULL)
      if (is.null(res) || status_code(res) != 200) {
        warning("Failed: ", GSM_ID)
        next
      }
      
      txt <- httr::content(res, "text", encoding = "UTF-8")
      organism <- str_match(txt, "!Sample_organism_ch1\\s*=\\s*([^\\r\\n]+)")[, 2]
      GSEs <- str_match_all(txt, "!Sample_series_id\\s*=\\s*(GSE[0-9]+)")[[1]]
      
      if (nrow(GSEs) == 0) {
        GSEs <- NA_character_
      } else {
        GSEs <- unique(GSEs[, 2])
      }
      
      GSE_of_GSMs <- c(GSE_of_GSMs, GSEs)
      Sys.sleep(0.2)
    }
  }
  GSE_IDs <- unique(GSE_IDs)
  
  log_file <- "data/original_data/1_dataset_curation/temp_GSE/0_process_GSE.log"
  sink(log_file, append = TRUE, split = TRUE)
  output_list <- process_GSE_v2(GSE_IDs,output_temp_path = "data/original_data/1_dataset_curation/temp_GSE")
  sink()
  
  return(do.call(rbind, output_list))
}


process_GSE_v2 <- function(GSE_IDs, remove_superseries = FALSE, organism = "Mus+musculus", output_temp_path) {
  
  output_list <- list()
  
  for (i in seq_along(GSE_IDs)) {
    GSE_ID <- GSE_IDs[i]
    GSE_url <- paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", GSE_ID)
    
    cat(i, "/", length(GSE_IDs), GSE_ID, " ")
    
    GSE_summary_df <- tryCatch(
      get_GSE_information(GSE_url, remove_superseries),
      error = function(e) {
        warning(GSE_ID, ": ", conditionMessage(e))
        NULL
      }
    )
    
    if (is.null(GSE_summary_df)) {
      cat("failed\n")
      next
    }
    
    target_organism <- gsub("\\+", " ", organism)
    
    if (any(grepl(target_organism, GSE_summary_df$Organism), na.rm = TRUE)) {
      cat("GSM...")
      
      GSE_summary_df <- tryCatch(
        get_GSM_information(GSE_summary_df),
        error = function(e) {
          warning(GSE_ID, ": ", conditionMessage(e))
          GSE_summary_df
        }
      )
      
      output_list[[GSE_ID]] <- GSE_summary_df
      cat("done!\n")
    } else {
      cat("done\n")
    }
    
    if ("GSM" %in% names(GSE_summary_df) &&
        any(!is.na(GSE_summary_df$GSM) & GSE_summary_df$GSM != "")) {
      write.csv(
        GSE_summary_df,
        file.path(output_temp_path, paste0(GSE_ID, ".csv")),
        row.names = FALSE
      )
    }
  }
  
  return(output_list)
}
