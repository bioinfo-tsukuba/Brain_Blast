
proportion_binomian_glmm <- function(pseudobulk.data, celltype = "Microglial cells") {
  
  s <- subset(pseudobulk.data, Celltype == celltype)
  
  set.seed(42)
  m <- glmer(
    cbind(nCell, total - nCell) ~ weeks_old * model + 
      (1|GSE) + (1|sex) + (1|scsn) + (1|GSM), 
    family = binomial,
    data = s
  )
  
  list <- list(original_data = s,
               model_data = m)
  
  return(list)
}