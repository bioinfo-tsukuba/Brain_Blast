

return_predicted_pseudobulk <- function(l, glmm_summary, genes) {
  
  list_expression <- list()
  list_predict <- list()
  d <- l$pseudo.count
  m <- l$metadata
  m$Age <- m$weeks_old
  
  for (i in genes) {
    Gene <- i
    m$Count <- d[i, ]
    m$Gene <- i
    m$Stat <- i
    
    g <- glmmTMB(Count ~ Age * Model + (1|GSE + GSM + sex + scsn), data = m)
    gsummary <- coefficients(summary(g))$cond
    
    if (NaN %in% gsummary[, "Pr(>|z|)"]) {
      
    } else {
      p <- ggpredict(g, terms = c("Age", "Model"))
      pdf <- as.data.frame(p)
      pdf$Gene <- i
      colnames(pdf) <- c("Age", "Count", "sd", "Low_CI", "High_CI", "Model", "Gene")
      
      label <- subset(glmm_summary, gene == i)
      tag <- paste0(c("Age", "WT", "Age x WT"), ": ", 
                    round(c(label[1,1], label[1,2], label[1,3]), 3), " (q=", 
                    round(c(label[1,6], label[1,7], label[1,8]), 3), ")")
      tag <- paste(c(i, tag), collapse = "\n")
      
      pdf$Stat <- tag
      m$Stat <- tag
      
      list_predict[[i]] <- pdf
    }
    
    
    list_expression[[i]] <- m
    
  }
  
  expressoin_df <- do.call(rbind, list_expression)
  pred_df <- do.call(rbind, list_predict)
  
  
  return(list(expressoin_df = expressoin_df, pred_df = pred_df))
}
