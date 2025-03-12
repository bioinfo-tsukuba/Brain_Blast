install.packages("lme4")
library(lme4)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(patchwork)
install.packages("sjPlot")
library(sjPlot)
install.packages("glmmTMB")
library(glmmTMB)


orig <- read.csv("~/BB/figures/data/3_subtype_analysis/3_1_sub_astrocyte_RNA_count_meta_information.csv")
colnames(orig)[1] <- "Celltype"

setwd("~/BB/while_repairing/report/250205~250218/data")
d <- read.csv("sub_astrocyte_RNA_count_meta_information.csv")
colnames(d)[1] <- "Celltype"


orig <- subset(orig, Celltype == "GFAP-low")
d <- subset(d, Celltype == "GFAP-low")

orig$type <- "All"
d$type <- "Habib"

d <- rbind(orig[, c("nCell", "nCount_RNA", "nFeature_RNA", "type")], d[, c("nCell", "nCount_RNA", "nFeature_RNA", "type")])

set.seed(42)
(ggplot(d, aes(type, nCount_RNA)) + geom_jitter(width = 0.25) + scale_y_continuous(trans = "log10", name = "nUMI") + scale_x_discrete(label = c("CTX", "HIP (Habib)"), name = "Sample")) |
  (ggplot(d, aes(type, nFeature_RNA)) + geom_jitter(width = 0.25) + scale_y_continuous(trans = "log10", name = "nFeature") + scale_x_discrete(label = c("CTX", "HIP (Habib)"), name = "Sample"))

setwd("~/BB/while_repairing/Habib/report/250218~250228/figure")
ggsave("GFAP-low_nUMI_nFeature.png", width = 4, height = 2.8)



setwd("~/BB/while_repairing/Habib/report/250218~250228/data")
d <- read.csv("sub_astrocyte_RNA_count_meta_information.csv")
colnames(d)[1] <- "Celltype"

sdf <- d %>% group_by(GSM) %>% mutate(Ratio = nCell / sum(nCell)) %>%
  group_by(GSM, Celltype) %>% summarise(Ratio = sum(Ratio))

# as not all datasets include all subtypes, create ratio 0 for subtypes that are not detected
sdf <- sdf %>% pivot_wider(names_from = Celltype, values_from = Ratio)
sdf[is.na(sdf)] <- 0
sdf <- sdf %>% pivot_longer(!GSM, names_to = "Celltype", values_to = "Ratio")

sdf <- subset(sdf, Celltype != "Unknown")

cdf <- sdf %>% group_by(Celltype) %>% summarise(position = max(Ratio), n = sum(Ratio > 0))

set.seed(42)
g3 <- ggplot(sdf, aes(reorder(Celltype, Ratio), Ratio)) +
  geom_jitter(width = 0.25, size = 0.1, alpha = 0.5) +
  geom_boxplot(outlier.size = 0, outlier.colour = "white", alpha = 0, linewidth = 0.5) +
  geom_text(aes(Celltype, position, label = n), cdf, nudge_y = 0.1, size = 3) +
  theme_minimal() +
  labs(x = "Identified astrocyte subtype", y = "Proportion", color = "Cell") +
  theme(legend.position = "", 
        panel.grid.major.y = element_blank(),
        panel.grid.minor.x = element_blank()) +
  coord_flip()




g1 <- plot.proportion(d, "GFAP-low")
g2 <- plot.proportion(d, "GFAP-high")

g3 | g1 | g2
setwd("~/BB/while_repairing/Habib/report/250218~250228/figure")
ggsave("astrocyte_subtype_proportion.png", width = 10, height = 2.4)



plot.proportion <- function(d, celltype = "GFAP-low") {
  colnames(d)[1] <- "Celltype"
  ncell <- d %>% group_by(GSM) %>% summarise(n = sum(nCell))
  
  d <- subset(d, Celltype == celltype)
  d$total <- ncell$n[match(d$GSM, ncell$GSM)]
  
  set.seed(42)
  m <- glm(
    cbind(nCell, total - nCell) ~ weeks_old * model, 
    family = binomial,
    data = d
  )
  s <- summary(m)
  
  s <- as.data.frame(coefficients(s))
  s$q <- p.adjust(s$`Pr(>|z|)`, method = "BH")
  s <- round(s[-1, c(1, 5)], 3)
  rownames(s) <- c("Age", "WT", "Age x WT")
  tag <- paste0(rownames(s), ": ", s$Estimate, " (q=", s$q, ")")
  tag <- paste(c("Effect size", tag), collapse = "\n")
  
  g <- plot_model(m, type = "pred", 
                  terms = c("weeks_old [all]", "model"))
  
  g <- ggplot_build(g)$data
  
  d1 <- d[, c("nCell", "total", "weeks_old", "model")]
  d1$Ratio <- d1$nCell / d1$total
  d2 <- data.frame(Ratio = g[[1]]$y,
                   weeks_old = g[[1]]$x,
                   model = g[[1]]$fill,
                   ymax = g[[2]]$ymax,
                   ymin = g[[2]]$ymin)
  d2$model <- c("WT", "AD")[match(d2$model, unique(d2$model))]
  
  label <- as.data.frame(table(d1$model))
  label <- paste0(label$Var1, " (n=", label$Freq, ")")
  
  ggplot(mapping = aes(weeks_old, Ratio, group = model)) +
    geom_ribbon(aes(ymax = ymax, ymin = ymin, fill = model), 
                d2, alpha = 0.15) +
    geom_line(aes(color = model), d2, size = 1.25) +
    geom_point(aes(color = model), d1, size = 1.5) +
    theme_bw() +
    labs(x = "Age (weeks)", y = "Proportion",
         fill = "Mouse model", color = "Mouse model",
         tag = tag) +
    ggtitle(celltype) +
    scale_y_continuous(labels = scales::percent) +
    scale_color_discrete(label = label) +
    scale_fill_discrete(label = label) +
    theme(legend.justification = "top",
          plot.tag.position = c(.7, .3),
          plot.tag = element_text(hjust = 0, size = 8),
          plot.margin = unit(c(0.5, 2.5, 0.5, 0.5), "lines"))
  
}




