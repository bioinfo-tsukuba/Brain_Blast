pseudo.bulk.list <- function(d, target.cells, genes) {
  l <- do.call(cbind, lapply(d, function(x) {
    if (target.cells %in% colnames(x)) {
      x <- log(x[rownames(x) %in% genes, target.cells, drop = F] / 
                 x[rownames(x) %in% genes, paste0("non ", target.cells), drop = F], base = 2)
      
      mat_aligned <- matrix(NA, 
                            nrow = length(genes), 
                            ncol = ncol(x))
      rownames(mat_aligned) <- genes
      mat_aligned[rownames(x), ] <- x[, 1]
      return(mat_aligned)
    }
  }))
  
  colnames(l) <- colnames(do.call(cbind, lapply(d, function(x) {
    if (target.cells %in% colnames(x)) {
      return(1)
    }
  })))
  
  l <- l[!(abs(apply(l, 1, function(x) mean(x, na.rm = T))) %in% c(0, NaN)), ]
  
  return(l)
}



Age_Model_gauss <- function(d, m) {
  
  genes <- rownames(d)
  
  # Register a parallel backend
  cl <- makeCluster(16) # Use one less than the number of cores
  registerDoParallel(cl)
  
  
  output <- foreach(i = 1:nrow(d),
                    .combine = rbind, 
                    .packages = c("glmmTMB")) %dopar% {
                      Gene <- genes[i]
                      m$Count <- as.numeric(d[Gene, ])
                      
                      # Fit the model
                      result <- tryCatch({
                        # Fit the model
                        
                        g <- glmmTMB(Count ~ Age * Model + (1 | GSE + GSM + Sex + Mesoregion), data = m)
                        
                        # Extract summary
                        s <- summary(g)
                        
                        grad <- data.frame(Name = "Max_grad", Value = max(g[["sdr"]][["gradient.fixed"]]), Effect = "Gradient")
                        re <- data.frame(Name = names(s$varcor$cond), Value = as.numeric(s$varcor$cond), Effect = "Random")
                        fe <- data.frame(Name = c("Intercept", "Age", "Model", "Age:Model"),
                                         Value = coefficients(s)$cond[, 1], Effect = "Fixed")
                        se <- data.frame(Name = c("Intercept", "Age", "Model", "Age:Model"),
                                         Value = coefficients(s)$cond[, 2], Effect = "SE")
                        p <- data.frame(Name = c("Intercept", "Age", "Model", "Age:Model"),
                                        Value = coefficients(s)$cond[, 4], Effect = "p-value")
                        conv <- data.frame(Name = "Conv_class", Value = (g$fit$convergence == 0) * 1, Effect = "Convergence")
                        
                        res <- rbind(grad, re, fe, se, p, conv)
                        res$Gene <- Gene
                        res
                      }, error = function(e) {
                        data.frame(Name = NA, Value = NA, Effect = NA, Gene = Gene)  # Return NULL for this iteration
                      })
                    }
  
  stopCluster(cl)
  
  return(output)
}

perform_glmm <- function(s, metadata) {
  
  sn_GSM <- which(metadata$scsn == "sn")
  sc_GSM <- which(metadata$scsn == "sc")
  
  list_sn <- Age_Model_gauss(s[, sn_GSM], metadata[sn_GSM, ])
  list_sc <- Age_Model_gauss(s[, sc_GSM], metadata[sc_GSM, ])
  
  p_sn <- list_sn %>% filter(Effect == "p-value") %>% 
    pivot_wider(
      names_from = Name,
      values_from = Value
    )
  p_sc <- list_sc %>% filter(Effect == "p-value") %>% 
    pivot_wider(
      names_from = Name,
      values_from = Value
    )
  
  p_sn$q_Age <- qvalue::qvalue(p_sn$Age)$qvalues
  p_sn$q_Model <- qvalue::qvalue(p_sn$Model)$qvalues
  p_sn$`q_Age:Model` <- qvalue::qvalue(p_sn$`Age:Model`)$qvalues
  p_sn <- p_sn[, c(-1, -3)]
  p_sc$q_Age <- qvalue::qvalue(p_sc$Age)$qvalues
  p_sc$q_Model <- qvalue::qvalue(p_sc$Model)$qvalues
  p_sc$`q_Age:Model` <- qvalue::qvalue(p_sc$`Age:Model`)$qvalues
  p_sc <- p_sc[, c(-1, -3)]
  
  fe_sn <- list_sn %>% filter(Effect == "Fixed") %>% 
    pivot_wider(
      names_from = Name,
      values_from = Value
    )
  p_sn[, 2:4] <- fe_sn[, 4:6]
  fe_sc <- list_sc %>% filter(Effect == "Fixed") %>% 
    pivot_wider(
      names_from = Name,
      values_from = Value
    )
  p_sc[, 2:4] <- fe_sc[, 4:6]
  p_sc$scsn <- "sc"
  p_sn$scsn <- "sn"
  p_df <- rbind(p_sc, p_sn)
  
  
  grad_sc <- list_sc %>% filter(Effect %in% c("Convergence", "Gradient")) %>%
    dplyr::select(Gene, Effect, Value) %>%
    pivot_wider(
      names_from = Effect,
      values_from = Value
    ) %>% mutate(scsn = "sc")
  grad_sn <- list_sn %>% filter(Effect %in% c("Convergence", "Gradient")) %>%
    dplyr::select(Gene, Effect, Value) %>%
    pivot_wider(
      names_from = Effect,
      values_from = Value
    ) %>% mutate(scsn = "sn")
  
  grad_df <- rbind(grad_sc, grad_sn)
  
  p_df_sig <- subset(p_df, q_Age < 0.05 | q_Model < 0.05 | `q_Age:Model` < 0.05)
  p_df_sig$Gradient <- grad_df$Gradient[match(paste0(p_df_sig$Gene, "_", p_df_sig$scsn), paste0(grad_df$Gene, "_", grad_df$scsn))]
  p_df_sig$Convergence <- grad_df$Convergence[match(paste0(p_df_sig$Gene, "_", p_df_sig$scsn), paste0(grad_df$Gene, "_", grad_df$scsn))]
  
  list_sc$scsn <- "sc"
  list_sn$scsn <- "sn"
  
  return(list(Significant_genes = p_df_sig, Gradient = grad_df, All_genes = p_df, All_output = rbind(list_sc, list_sn)))
}
