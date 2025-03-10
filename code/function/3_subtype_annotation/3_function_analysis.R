

proportion_glmm <- function(d, metadata, target) {
  colnames(d)[1] <- "Celltype"
  d$sex[d$sex == "unspecified"] <- "Unknown"
  d$scsn <- metadata$cell_or_nuclei[match(d$GSM, metadata$GSM)]
  
  
  ncell <- d %>% group_by(GSM) %>% summarise(n = sum(nCell))
  
  d <- subset(d, Celltype == target)
  d$total <- ncell$n[match(d$GSM, ncell$GSM)]
  
  set.seed(42)
  m <- glmer(
    cbind(nCell, total - nCell) ~ weeks_old * model + 
      (1|GSE) + (1|sex) + (1|scsn) + (1|GSM), 
    family = binomial,
    data = d
  )
  
  list <- list(original_data = d,
               model_data = m)
  
  return(list)
}