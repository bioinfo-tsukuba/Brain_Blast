library(ggplot2)
library(dplyr)
library(tidyverse)
library(patchwork)


colorBlindGrey8   <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

setwd("~/BB/metadata")
meta <- read.csv("3_all_criteria_true_datasets.csv")
rownames(meta) <- meta$GSM

setwd("~/BB/figures/data/2_semi_automated_celltype_annotation")
d <- read.csv("2_2_celltype_RNA_count_meta_information.csv")

d$scsn <- meta[d$GSM, "cell_or_nuclei"]


colnames(d)[1] <- "Celltype"
d$Celltype[d$Celltype %in% c("Mature neurons", "Dopaminergic neurons", "Cholinergic neurons")] <-"Neurons"

d$Celltype[d$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
d$Celltype[d$Celltype == "Microglial cells"] <- "Microglia"
d$Celltype[d$Celltype == "GABAergic neurons"] <- "IN"
d$Celltype[d$Celltype == "Glutamatergic neurons"] <- "EN"
d$Celltype[d$Celltype == "Oligodendrocytes"] <- "ODC"
d$Celltype[d$Celltype == "Endothelial cells"] <- "EC"


df <- d %>% filter(Celltype %in% c("IN", "EN", "OPC", "Astrocytes", "Microglia", "ODC", "EC"))
df$Celltype <- factor(df$Celltype, levels = c("EN", "IN", "OPC", "Astrocytes", "Microglia", "ODC", "EC"))

s <- df %>% group_by(Celltype, scsn) %>%
  summarise(len = length(unique(GSM)))
s <- s %>% group_by(Celltype) %>% summarise(n = paste0(" (n=", max(len), ")")) # min and max were same
label <- paste0(s$Celltype, s$n)
label <- label[c(3, 4, 7, 1, 5, 6, 2)]

set.seed(42)
g1 <- ggplot(df, aes(Celltype, nCount_RNA, group = paste0(scsn, Celltype))) +
  geom_boxplot(aes(fill = scsn), outlier.size = 0, outlier.colour = "white", linewidth = 0.5) +
  geom_jitter(aes(color = Celltype), size = 0.75, alpha = 0.5,
              position = position_jitterdodge(jitter.width = 0.75, dodge.width = 0.75)) +
  scale_color_manual(values = colorBlindGrey8[1:7]) +
  scale_fill_manual(values = c("white", "gray85")) +
  theme_minimal() +
  labs(x = "Celltype", y = "UMI", color = "Celltype") +
  scale_y_continuous(trans = "log10") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



df <- d %>% group_by(scsn, GSM) %>% filter(Celltype != "Neurons") %>%
  mutate(filter = sum(c("IN", "EN", "OPC", "Astrocytes", "Microglia", "ODC", "EC") %in% Celltype) == 7) %>%
  filter(filter == T)

sdf <- df %>% group_by(scsn, GSM) %>% mutate(Ratio = nCell / sum(nCell)) %>%
  group_by(scsn, GSM, Celltype) %>% summarise(Ratio = sum(Ratio))

sdf$Celltype <- factor(sdf$Celltype, 
                       levels = c("EN", "IN", "OPC", "Astrocytes", "Microglia", "ODC", "EC"))

set.seed(42)
g2 <- ggplot(sdf, aes(Celltype, Ratio, group = paste0(scsn, Celltype))) +
  geom_boxplot(aes(fill = scsn), outlier.size = 0, outlier.colour = "white", linewidth = 0.5) +
  geom_jitter(aes(color = Celltype), size = 0.75, alpha = 0.5,
              position = position_jitterdodge(jitter.width = 0.75, dodge.width = 0.75)) +
  scale_color_manual(values = colorBlindGrey8[1:7]) +
  scale_fill_manual(values = c("white", "gray85")) +
  theme_minimal() +
  labs(x = "Celltype", y = "Proportion", color = "Cell") +
  scale_y_continuous(trans = "log10", breaks = c(0.01, 0.03, 0.1, 0.3, 0.9), expand = expansion(mult = c(0.1, 0.1))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "")

g2 | g1

setwd("~/BB/figures/output/NASH")
ggsave("2_2_celltype_UMI_population_violin_box_scsn.pdf",
       width = 9.6, height = 3)








