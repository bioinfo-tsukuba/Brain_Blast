
# --- helpers ---

# 1) From a GSM id (e.g., "GSM1234567"), fetch BioSample IDs ("SAMN...") from the GEO page
get_samn_from_gsm <- function(gsm_id) {
  url <- paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", gsm_id)
  pg <- tryCatch(read_html(url), error = function(e) NULL)
  if (is.null(pg)) return(NA_character_)
  
  samn_a <- html_elements(pg, "a") |> html_text2()
  samn_txt <- html_text2(pg)
  
  sams <- c(samn_a, samn_txt) |>
    str_extract_all("\\bSAMN\\d+\\b") |>
    unlist() |>
    unique()
  
  if (length(sams) == 0) NA_character_ else sams
}

# 2) From a SAMN id, fetch attributes via E-utilities (EFetch, XML), return a named list
#    with exactly-matching "sex" / "age" if present (case-insensitive on attribute_name)
get_biosample_attrs <- function(samn) {
  # EFetch endpoint (BioSample, XML)
  efetch_url <- paste0(
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?",
    "db=biosample&id=", samn, "&retmode=xml"
  )
  
  xml <- tryCatch(read_xml(efetch_url), error = function(e) NULL)
  if (is.null(xml)) return(tibble(samn = samn, attr = character(0), value = character(0)))
  
  # Attributes live under //BioSample/Attributes/Attribute
  attrs <- xml_find_all(xml, ".//BioSample/Attributes/Attribute")
  if (length(attrs) == 0) {
    # some records use DocumentSummary in docsum format—this call is XML record view
    return(tibble(samn = samn, attr = character(0), value = character(0)))
  }
  
  # attribute_name can vary; we match exactly "sex" or "age" on attribute_name (case-insensitive)
  attr_names <- xml_attr(attrs, "attribute_name")
  attr_vals  <- xml_text(attrs)
  
  df <- tibble(
    samn = samn,
    attribute_name = attr_names,
    value = attr_vals
  )
  
  df |>
    filter(!is.na(attribute_name)) |>
    filter(tolower(attribute_name) %in% c("sex", "age")) |>
    transmute(samn, attr = tolower(attribute_name), value)
}

# 3) Vectorized wrappers with polite rate limiting (NCBI asks to throttle)
fetch_samn_for_gsm_vec <- function(gsm_ids, pause_sec = 0.5) {
  map(gsm_ids, ~{ Sys.sleep(pause_sec); get_samn_from_gsm(.x) })
}

fetch_attrs_for_samn_vec <- function(samn_ids, pause_sec = 0.5) {
  map_dfr(samn_ids, ~{ Sys.sleep(pause_sec); get_biosample_attrs(.x) })
}


# --- BioSample 属性をすべて取得して named list で返す（重複は配列化） ---
library(rvest)
library(dplyr)
library(stringr)
library(httr)


get_biosample_attr_map <- function(samn) {
  # EFetch endpoint (BioSample, XML)
  url <- paste0("https://www.ncbi.nlm.nih.gov/biosample/", samn)
  
  max_tries <- 3
  error_rate <- 0
  txt <- NULL
  
  while (error_rate < max_tries && is.null(txt)) {
    txt <- tryCatch(GET(url, timeout(30)) %>% content("text"), error = function(e) NULL)
    if (is.null(txt)) {
      error_rate <- error_rate + 1
      Sys.sleep(1)
    }
  }
  
  if (!is.null(txt)) {
    txt_attr <- position(txt, start = ">Attributes<", add.start = F)
    if (grepl(">No attributes<", txt_attr)) {
      return(NULL)
    } else {
      attr_list <- strsplit(txt_attr, "<th>")[[1]]
      attr_names <- unlist(lapply(attr_list[-1], function(x) {
        strsplit(x, "</th>")[[1]][1]
      }))
      attr_vals <- unlist(lapply(attr_list[-1], function(x) {
        strsplit(strsplit(x, "<td>")[[1]][2], "</td>")[[1]][1]
      }))
      
      attr_list <- split(attr_vals, attr_names)
      
      return(attr_list)
    }
  } else {
    return(NULL)
  }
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

