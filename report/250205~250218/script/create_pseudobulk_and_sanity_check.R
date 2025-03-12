library(ggplot2)
library(patchwork)
library(openxlsx)
library(dplyr)
library(tidyverse)


setwd("~/BB/while_repairing/Habib/seurat_object/original")
list <- list()

for (i in list.files("~/BB/while_repairing/Habib/seurat_object/original")) {
  s <- readRDS(i)
  
  s <- NormalizeData(s, verbose = F)
  d <- s@assays$RNA@data
  d <- apply(d, 1, median)
  
  d <- exp(d)
  
  list[[strsplit(i, "_")[[1]][2]]] <- d
}


d <- do.call(cbind, list)

setwd("~/BB/while_repairing/Habib/report/250218~250228/data")
write.csv(d, "pseudobulk_median_count.csv")



database.path <- "~/BB/annotationdb/ScTypeDB_mouse_v3.xlsx"
source_db <- "ScType"
database <- "Brain"

xl <- read.xlsx(database.path)
xl <- subset(xl, tissueType == database & databasename == source_db)

gs_positive <- as.list(apply(xl, 1, function(x) strsplit(x[3], ",")[[1]]))
num <- as.numeric(which(is.na(gs_positive)))
for (i in num) {
  gs_positive[[i]] <- as.character(NULL)
}
names(gs_positive) <- xl$cellName

gs <- data.frame(Gene = unlist(gs_positive),
                 Celltype = rep(names(gs_positive), unlist(lapply(gs_positive, length))))
setwd("~/BB/while_repairing/Habib/report/250218~250228/data")
# write.csv(gs, "neural_celltype_markers.csv", row.names = F)



gs <- subset(gs, Celltype %in% c("Astrocytes", "Microglial cells", "Oligodendrocytes"))

setwd("~/BB/while_repairing/Habib/report/250218~250228/data")
d <- read.csv("pseudobulk_median_count.csv", row.names = 1)

d <- d[rownames(d) %in% unique(gs$Gene), ]

d <- data.frame(GSM = rep(colnames(d), each = nrow(d)), 
                Count = matrix(as.matrix(d), ncol = 1),
                Gene = rep(rownames(d), ncol(d)))
d$Marker <- gs$Celltype[match(d$Gene, gs$Gene)]

ggplot(d, aes(reorder(Gene, -Count), Count)) +
  geom_violin(scale = "width") +
  geom_jitter(size = 0.1, width = 0.25) +
  facet_grid(.~Marker, scales = "free_x", space='free') +
  scale_y_continuous(trans = "log10") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Marker genes", y = "Normalized median\npseudobulk count")

setwd("~/BB/while_repairing/Habib/report/250218~250228/figure")
ggsave("median_count_violin_marker_genes.png", width = 8.5, height = 2.4)





