

get_GSM_data_description <- function(paper_list_using_mice_RNA) {
  GSM_description_list <- c()
  
  gse <- paper_list_using_mice_RNA$GSE
  
  for (i in gse) {
    GSM_description <- getGEO(i, GSEMatrix = F) # if you choose TRUE, here sequencing data will be downloaded
    GSM_description <- lapply(GSM_description@gsms, function(x) lapply(x@header, function(y) paste(y, collapse = " ")))
    
    GSM_description_list <- c(GSM_description_list, GSM_description)
  }
  
  
  GSM_ID <- unique(unlist(lapply(GSM_description_list, names)))
  dummy_list <- rep("", length(GSM_ID))
  names(dummy_list) <- GSM_ID
  
  df <- do.call(cbind.data.frame, lapply(GSM_description_list, function(x) {
    descriptions <- unlist(x)
    
    dummy_list[names(x)] <- descriptions
    return(dummy_list)
  }))
  
  df <- as.data.frame(t(df))
  
  return(df)
}


filter_RNA_and_region <- function(GSM_description, region = "Cortex") {
  GSM_description_RNA <- GSM_description[grep("RNA", GSM_description$library_strategy), ]
  
  region_key_wrods <- get_region_base_filter_words(region)
  target.GSMs <- unique(unlist(lapply(region_key_wrods, function(word) {
    c(grep(word, tolower(GSM_description_RNA$characteristics_ch1)),
      grep(word, tolower(GSM_description_RNA$extract_protocol_ch1)),
      grep(word, tolower(GSM_description_RNA$source_name_ch1)))
  })))
  
  filtered_GSM_description_RNA <- GSM_description_RNA[target.GSMs, ]
  
  data.list <- data.frame(filtered_GSM_description_RNA$geo_accession,
                          filtered_GSM_description_RNA$series_id,
                          filtered_GSM_description_RNA$characteristics_ch1,
                          filtered_GSM_description_RNA$title,
                          filtered_GSM_description_RNA$source_name_ch1,
                          filtered_GSM_description_RNA$growth_protocol_ch1,
                          filtered_GSM_description_RNA$treatment_protocol_ch1,
                          filtered_GSM_description_RNA$extract_protocol_ch1)
  data.list[is.na(data.list)] <- ""
  colnames(data.list) <- c("GSM", "GSE", "characteristics", "title",
                           "source", "growth", "treatment", "extract")
  
  return(data.list)
}



get_region_base_filter_words <- function(region = "Cortex") {
  available_regions <- c("Cortex", "Hippocampus", "Striatum", "Thalamus", "Hypothalamus", "Cerebellum")
  if (region %in% available_regions) {
  } else {
    stop("the region you specified is not available")
  }
  
  if (region == "Cortex") {
    return(c("cortex", "cortical"))
  } 
  if (region == "Hippocampus") {
    return(c("hippocampus", "hippocampal"))
  } 
  if (region == "Striatum") {
    return(c("striatum", "striatal"))
  } 
  if (region == "Thalamus") {
    return(c("thalamus"))
  } 
  if (region == "Hypothalamus") {
    return(c("hypothalamus"))
  } 
  if (region == "Cerebellum") {
    return(c("cerebellum"))
  } 
}





