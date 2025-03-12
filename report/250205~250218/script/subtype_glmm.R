install.packages("glmmTMB") # ver 1.1.10
library(glmmTMB)

library(dplyr)
library(tidyverse)

library(foreach)
library(doParallel)

library(clusterProfiler)
library(org.Mm.eg.db)


setwd("~/BB/metadata")
genes <- read.csv("reference_genes.csv", row.names = 1)
genes <- genes$x


setwd("~/BB/while_repairing/Habib/metadata")
metadata <- read.csv("Habib_N_2020.csv")

setwd("~/BB/while_repairing/Habib/report/250218~250228/data")
d <- readRDS("sub_astrocyte_median_count.rds")

pm <- pseudo.bulk.list(d, "GFAP-low", genes, metadata)

# saveRDS(pm, "GFAP-low_log2FC_pseudobulk_list.rds")

setwd("~/BB/while_repairing/Habib/report/250218~250228/data")
pm <- readRDS("GFAP-low_log2FC_pseudobulk_list.rds")

d <- pm$pseudo.count
m <- pm$metadata

m$Age <- m$weeks_old
output <- Age_FC_Model(d, m)

# write.csv(output, "GFAP-low_Weeks_old_FC_Model.csv", row.names = F)


output <- read.csv("GFAP-low_Weeks_old_FC_Model.csv")

am <- glmm_qval(output)

df <- data.frame(age = am$E_Age, model = am$E_WT, inter = am$E_Age.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Age > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Age.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Age, Q_WT = am$Q_WT, Q_inter = am$Q_Age.WT)


levels <- c("A*W*I*", "A*WI*", "AW*I*", "A*W*I", "AWI*", "AW*I", "A*WI", "AWI")
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))

# write.csv(df, "GFAP-low_Weeks_old_FC_Model_summary.csv", row.names = F)


genes <- subset(df, stat != "AWI")$gene
all_genes <- df$gene

ego <- enrichGO(
  gene=genes, 
  universe = all_genes,
  OrgDb=org.Mm.eg.db,
  ont="BP", 
  pvalueCutoff=0.01,
  qvalueCutoff=0.05,
  keyType = "SYMBOL"
)


saveRDS(ego, "GFAP-low_Weeks_old_enrich.rds")


result <- ego@result
result1 <- subset(result, pvalue < 0.01)
result2 <- subset(result1, qvalue < 0.05)

cat(paste0("Can you suggest three reliable biological functions in ", 
           "astrocytes", 
           " based on these gene list? You have to describe including title of gene function and list of genes.\n",
           paste(genes, collapse = " ")))





pseudo.bulk.list <- function(d, target.cells, genes, metadata) {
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
  
  m <- metadata
  rownames(m) <- metadata$GSM
  m <- m[colnames(l), c("GSE", "GSM", "weeks_old", "sex", "cell_or_nuclei", "generalized_model")]
  colnames(m) <- c("GSE", "GSM", "weeks_old", "sex", "scsn", "Model")
  
  return(list(pseudo.count = l, metadata = m))
}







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
                        g <- glmmTMB(Count ~ Age * Model, data = m)
                        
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





glmm_qval <- function(data) {
  pvals <- data[, grepl("P_", colnames(data))]
  
  qvals <- apply(pvals, 2, function(x) { # reference https://github.com/myles-lewis/glmmSeq/blob/master/R/glmmQvals.R
    out <- rep_len(NA, length(x))
    qv <- try(qvalue(x[!is.na(x)])$qvalues, silent = TRUE)
    if (!inherits(qv, 'try-error')) {
      out[!is.na(x)] <- qv
    } else {
      out[!is.na(x)] <- p.adjust(x[!is.na(x)], method='BH')
    }
    out
  })
  
  colnames(qvals) <- gsub("P_", "Q_", colnames(qvals))
  
  return(cbind(data, qvals))
}


