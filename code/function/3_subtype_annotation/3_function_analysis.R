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




get_mean_95CI <- function(s, list, metadata, gene = NULL) {
  nd <- expand.grid(
    Age   = rep(seq(min(metadata$Age, na.rm = T), max(metadata$Age, na.rm = T), length = 20)),
    Model = c("AD", "WT")
  )
  
  metadata$Count <- as.numeric(s[gene, ])
  
  m <- subset(metadata, scsn == "sn")
  m$Model <- as.factor(m$Model)
  g <- glmmTMB(Count ~ Age * Model + (1 | GSE + GSM + Sex + Mesoregion), data = m)
  
  n_sn <- paste0(" (AD: n = ", sum(m$Model == "AD"), "; WT: n = ", sum(m$Model == "WT"), ")")
  
  
  # 例：glmmTMB オブジェクト g
  beta  <- fixef(g)$cond               # named vector of β̂
  Vbeta <- vcov(g)$cond                # 同じ順序の分散共分散行列
  
  X <- model.matrix(~ Age * Model, nd)
  
  eta_hat <- X %*% beta                          # 予測値（リンクスケール）
  se_eta  <- sqrt(diag(X %*% Vbeta %*% t(X)))    # Δ法で SE
  
  alpha <- 0.05
  z     <- qnorm(1 - alpha/2)                    # =1.96
  lower_eta <- eta_hat - z * se_eta
  upper_eta <- eta_hat + z * se_eta
  
  # 応答スケールへ戻す
  nd$Count    <- as.numeric(eta_hat)
  nd$lower  <- as.numeric(lower_eta)
  nd$upper  <- as.numeric(upper_eta)
  nd$scsn <- "sn"
  
  
  nd2 <- expand.grid(
    Age   = rep(seq(min(metadata$Age), max(metadata$Age), length = 20)),
    Model = c("AD", "WT")
  )
  
  metadata$Count <- as.numeric(s[gene, ])
  
  m <- subset(metadata, scsn == "sc")
  m$Model <- as.factor(m$Model)
  g <- glmmTMB(Count ~ Age * Model + (1 | GSE + GSM + Sex + Mesoregion), data = m)
  
  n_sc <- paste0(" (AD: n = ", sum(m$Model == "AD"), "; WT: n = ", sum(m$Model == "WT"), ")")
  
  
  # 例：glmmTMB オブジェクト g
  beta  <- fixef(g)$cond               # named vector of β̂
  Vbeta <- vcov(g)$cond                # 同じ順序の分散共分散行列
  
  X <- model.matrix(~ Age * Model, nd)
  
  eta_hat <- X %*% beta                          # 予測値（リンクスケール）
  se_eta  <- sqrt(diag(X %*% Vbeta %*% t(X)))    # Δ法で SE
  
  alpha <- 0.05
  z     <- qnorm(1 - alpha/2)                    # =1.96
  lower_eta <- eta_hat - z * se_eta
  upper_eta <- eta_hat + z * se_eta
  
  # 応答スケールへ戻す
  nd2$Count    <- as.numeric(eta_hat)
  nd2$lower  <- as.numeric(lower_eta)
  nd2$upper  <- as.numeric(upper_eta)
  nd2$scsn <- "sc"
  
  pred_df <- rbind(nd, nd2)
  pred_df$Type <- "Predicted"
  
  m <- metadata[, c("Age", "Model", "Count")]
  m$lower <- NA
  m$upper <- NA
  m$scsn <- metadata$scsn
  m$Type <- "Actual"
  
  effect <- list$All_genes
  effect <- subset(effect, Gene == gene)
  
  
  q1 <- ifelse(round(effect$q_Age[effect$scsn == "sn"], 3) == 0, " (q < 0.001)", paste0(" (q = ", round(effect$q_Age[effect$scsn == "sn"], 3), ")"))
  q2 <- ifelse(round(effect$q_Model[effect$scsn == "sn"], 3) == 0, " (q < 0.001)", paste0(" (q = ", round(effect$q_Model[effect$scsn == "sn"], 3), ")"))
  q3 <- ifelse(round(effect$`q_Age:Model`[effect$scsn == "sn"], 3) == 0, " (q < 0.001)", paste0(" (q = ", round(effect$`q_Age:Model`[effect$scsn == "sn"], 3), ")"))
  
  effe_sn <- paste0("sn", n_sn, "\nAge: ", round(effect$Age[effect$scsn == "sn"], 3), q1, "\n",
                    "WT: ", round(effect$Model[effect$scsn == "sn"], 3), q2, "\n",
                    "Age x WT: ", round(effect$`Age:Model`[effect$scsn == "sn"], 3), q3)
  
  
  n <- paste0(" (AD: n = ", sum(m$Model == "AD"), "; WT: n = ", sum(m$Model == "WT"), ")")
  
  q1 <- ifelse(round(effect$q_Age[effect$scsn == "sc"], 3) == 0, " (q < 0.001)", paste0(" (q = ", round(effect$q_Age[effect$scsn == "sc"], 3), ")"))
  q2 <- ifelse(round(effect$q_Model[effect$scsn == "sc"], 3) == 0, " (q < 0.001)", paste0(" (q = ", round(effect$q_Model[effect$scsn == "sc"], 3), ")"))
  q3 <- ifelse(round(effect$`q_Age:Model`[effect$scsn == "sc"], 3) == 0, " (q < 0.001)", paste0(" (q = ", round(effect$`q_Age:Model`[effect$scsn == "sc"], 3), ")"))
  
  effe_sc <- paste0("sc", n_sc, "\nAge: ", round(effect$Age[effect$scsn == "sc"], 3), q1, "\n",
                    "WT: ", round(effect$Model[effect$scsn == "sc"], 3), q2, "\n",
                    "Age x WT: ", round(effect$`Age:Model`[effect$scsn == "sc"], 3), q3)
  
  
  effe <- data.frame(Age = NA, Model = NA, Count = NA, lower = NA, upper = NA,
                     scsn = c("sc", "sn"), Type = c(effe_sc, effe_sn))
  
  pred_df <- rbind(effe, pred_df, m)
  pred_df$Gene <- gene
  
  
  return(pred_df)
}



