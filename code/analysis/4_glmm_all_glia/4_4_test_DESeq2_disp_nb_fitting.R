library(lme4)
library(dplyr)
library(tidyverse)
library(DESeq2)


# for microglia

setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
l <- readRDS("4_1_microglia_pseudobulk_list.rds")

d <- l$pseudo.count
m <- l$metadata

m$Age <- c(0, 1)[1 + 1 * (m$weeks_old > 30)]
output1 <- Age_Model(d, m)

m$Age <- m$weeks_old
output2 <- Age_Model(d, m)


disp.genes <- apply(d, 1, function(x){
  (var(x, na.rm=TRUE)-mean(x, na.rm=TRUE))/(mean(x, na.rm=TRUE)**2)
})


dds <- DESeqDataSetFromTximport(txi = d, colData = m, design = ~ 1)
dds <- DESeq(dds)
dispersions <- setNames(dispersions(dds), rownames(txi$counts))

