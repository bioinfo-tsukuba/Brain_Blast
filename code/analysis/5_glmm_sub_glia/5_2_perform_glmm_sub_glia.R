library(lme4)
library(dplyr)
library(tidyverse)

library(foreach)
library(doParallel)


# for microglia

setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
l <- readRDS("5_1_DAM1_pseudobulk_list.rds")

d <- l$pseudo.count
m <- l$metadata

m$Age <- c(0, 1)[1 + 1 * (m$weeks_old > 30)]
output1 <- Age_Model(d, m)

m$Age <- m$weeks_old
output2 <- Age_Model(d, m)

write.csv(output1, "5_2_DAM1_binarized_Age_Model.csv", row.names = F)
write.csv(output2, "5_2_DAM1_Weeks_old_Model.csv", row.names = F)



# for astrocyte

setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
l <- readRDS("5_1_GFAP-low_pseudobulk_list.rds")

d <- l$pseudo.count
m <- l$metadata

m$Age <- c(0, 1)[1 + 1 * (m$weeks_old > 30)]
output1 <- Age_Model(d, m)

m$Age <- m$weeks_old
output2 <- Age_Model(d, m)

write.csv(output1, "5_2_GFAP-low_binarized_Age_Model.csv", row.names = F)
write.csv(output2, "5_2_GFAP-low_Weeks_old_Model.csv", row.names = F)


# for oligodendrocyte

setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
l <- readRDS("5_1_Int.1_pseudobulk_list.rds")

d <- l$pseudo.count
m <- l$metadata

m$Age <- c(0, 1)[1 + 1 * (m$weeks_old > 30)]
output1 <- Age_Model(d, m)

m$Age <- m$weeks_old
output2 <- Age_Model(d, m)

write.csv(output1, "5_2_Int.1_binarized_Age_Model.csv", row.names = F)
write.csv(output2, "5_2_Int.1_Weeks_old_Model.csv", row.names = F)







Age_Model <- function(d, m) {
  disp.genes <- apply(d, 1, function(x){
    (var(x, na.rm=TRUE)-mean(x, na.rm=TRUE))/(mean(x, na.rm=TRUE)**2)
  })
  
  disp.genes <- disp.genes[disp.genes > 0]
  
  genes <- names(disp.genes)
  
  # Register a parallel backend
  cl <- makeCluster(8) # Use one less than the number of cores
  registerDoParallel(cl)
  
  
  output <- foreach(i = 1:length(disp.genes),
                    .combine = rbind, 
                    .packages = c("lme4", "MASS")) %dopar% {
                      disp <- disp.genes[i]
                      Gene <- genes[i]
                      m$Count <- d[Gene, ]
                      
                      
                      # Fit the model
                      result <- tryCatch({
                        # Fit the model
                        
                        # reference: https://github.com/myles-lewis/glmmSeq/blob/master/R/glmmSeq.R
                        g <- glmer(Count ~ Age * Model + (1|GSE) + (1|GSM) + (1|sex) + (1|scsn), 
                                   data = m, family = MASS::negative.binomial(theta = 1/disp))
                        
                        # Extract summary
                        s <- summary(g)
                        
                        # Extract coefficients
                        c <- coefficients(s)[-1, c(1, 4)]
                        c <- matrix(c, nrow = 1, dimnames = list(i, paste0(rep(c("E_", "P_"), each = 3), rep(c("Younger", "WT", "Younger:WT"), 2))))
                        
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

