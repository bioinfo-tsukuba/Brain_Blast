library(httr)
library(dplyr)

d <- GET("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143758")
d <- d %>% content("text", encoding = "UTF-8")

s <- strsplit(d, ">GSM4276")
s <- lapply(s[[1]], function(x) strsplit(x, "</td>\n</tr>")[[1]][1])

s <- unlist(s)[-1]
df <- do.call(rbind, lapply(s, function(x) {
  x1 <- strsplit(x, "<")[[1]][1]
  x2 <- strsplit(x, "\">")[[1]][2]
  
  return(data.frame(x1, x2))
}))

colnames(df) <- c("GSM_last_three_digits", "File_name")

setwd("~/BB/while_repairing/Habib/metadata")
write.csv(df, "File_name_metadata.csv", row.names = F)


setwd("~/BB/while_repairing/Habib/original_data")
d <- read.csv("GSE143758_Admouse_Hippocampus_3TimeCourses_Astrocytes_WT_AD_Aging.csv", sep = ";", row.names = 1)

sample <- colnames(d)
l <- unlist(lapply(strsplit(sample, "_"), function(x) x[length(x) - 1]))



d <- read.csv("GSE143758_Admouse_Crtx_7-10m_Astrocytes_UMIcounts.csv", sep = ";", row.names = 1)
sample <- colnames(d)
l <- unlist(lapply(strsplit(sample, "_"), function(x) x[length(x) - 1]))

unique(l)


d <- read.table("GSE143758_Admouse_Hippocampus_7m_AllNuclei_UMIcounts.txt", sep = "\t", row.names = 1)
sample <- colnames(d)
l <- unlist(lapply(strsplit(sample, "_"), function(x) x[length(x) - 1]))

unique(l)





