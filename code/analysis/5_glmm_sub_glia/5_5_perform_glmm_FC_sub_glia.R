install.packages("glmmTMB") # ver 1.1.10
library(glmmTMB)

library(dplyr)
library(tidyverse)

library(foreach)
library(doParallel)


# for microglia

setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
l <- readRDS("5_4_DAM1_log2FC_pseudobulk_list.rds")

d <- l$pseudo.count
m <- l$metadata

m$Age <- c(0, 1)[1 + 1 * (m$weeks_old > 30)]
output1 <- Age_Model(d, m)

m$Age <- m$weeks_old
output2 <- Age_Model(d, m)

write.csv(output1, "5_4_DAM1_binarized_Age_FC_Model.csv", row.names = F)
write.csv(output2, "5_4_DAM1_Weeks_old_FC_Model.csv", row.names = F)



# for astrocyte

setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
l <- readRDS("5_4_GFAP-low_log2FC_pseudobulk_list.rds")

d <- l$pseudo.count
m <- l$metadata

m$Age <- c(0, 1)[1 + 1 * (m$weeks_old > 30)]
output1 <- Age_FC_Model(d, m)

m$Age <- m$weeks_old
output2 <- Age_FC_Model(d, m)

write.csv(output1, "5_4_GFAP-low_binarized_Age_FC_Model.csv", row.names = F)
write.csv(output2, "5_4_GFAP-low_Weeks_old_FC_Model.csv", row.names = F)


# for oligodendrocyte

setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
l <- readRDS("5_4_Int.1_log2FC_pseudobulk_list.rds")

d <- l$pseudo.count
m <- l$metadata

m$Age <- c(0, 1)[1 + 1 * (m$weeks_old > 30)]
output1 <- Age_FC_Model(d, m)

m$Age <- m$weeks_old
output2 <- Age_FC_Model(d, m)

write.csv(output1, "5_5_Int.1_binarized_Age_FC_Model.csv", row.names = F)
write.csv(output2, "5_5_Int.1_Weeks_old_FC_Model.csv", row.names = F)







Age_FC_Model <- function(d, m) {
  genes <- rownames(d)
  
  
  # Register a parallel backend
  cl <- makeCluster(8) # Use one less than the number of cores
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

