



Age_FC_Model <- function(d, m) {
  genes <- rownames(d)
  
  
  # Register a parallel backend
  cl <- makeCluster(16) # Use one less than the number of cores
  registerDoParallel(cl)
  
  
  output <- foreach(i = 1:length(genes),
                    .combine = rbind, 
                    .packages = c("glmmTMB")) %dopar% {
                      Gene <- genes[i]
                      m$Count <- d[i, ]
                      
                      
                      # Fit the model
                      result <- tryCatch({
                        # Fit the model
                        g <- glmmTMB(Count ~ Age * Model + (1|GSE + GSM + sex + scsn), data = m)
                        
                        # Extract summary
                        s <- summary(g)
                        
                        # Extract coefficients
                        c <- coefficients(s)$cond[-1, c(1, 4)]
                        c <- matrix(c, nrow = 1, dimnames = list(i, paste0(rep(c("E_", "P_"), each = 3), rep(c("Age", "WT", "Age.WT"), 2))))
                        
                        # Extract AIC
                        a <- t(as.matrix(s$AICtab))
                        
                        # Combine results for this iteration
                        cbind.data.frame(Gene, c, a)
                      }, error = function(e) {
                        # Print a message when an error occurs
                        cat(sprintf("Error in iteration %d for gene %s: %s\n", i, Gene, conditionMessage(e)))
                        NULL  # Return NULL for this iteration
                      })
                      
                      result
                    }
  
  stopCluster(cl)
  
  
  return(output)
}

