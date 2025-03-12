library(ggplot2)
library(dplyr)
library(tidyverse)
library(patchwork)
install.packages("sjPlot")
library(sjPlot)



setwd("~/BB/figures/data/3_subtype_analysis")
list <- readRDS("3_3_Int.1_astrocyte_proportion_change_over_time.rds")

plot_predict(list, print.summary = F)

setwd("~/BB/while_repairing")
ggsave("NASH_3_3_Int.1_astrocyte_proportion_change.pdf", width = 4, height = 2.6)



plot_predict <- function(list, print.summary = T) {
  d <- list$original_data
  celltype <- unique(d$Celltype)
  
  s <- summary(list$model_data)
  
  if (print.summary) {
    print(s)
  }
  
  s <- as.data.frame(coefficients(s))
  s$q <- p.adjust(s$`Pr(>|z|)`, method = "BH")
  s <- round(s[-1, c(1, 5)], 3)
  rownames(s) <- c("Age", "WT", "Age x WT")
  tag <- paste0(rownames(s), ": ", s$Estimate, " (q=", s$q, ")")
  tag <- paste(c("Effect size", tag), collapse = "\n")
  
  
  g <- plot_model(list$model_data, type = "pred", 
                  terms = c("weeks_old [all]", "model"))
  
  g <- ggplot_build(g)$data
  
  d1 <- d[, c("nCell", "total", "weeks_old", "model")]
  d1$Ratio <- d1$nCell / d1$total
  d2 <- data.frame(Ratio = g[[1]]$y,
                   weeks_old = g[[1]]$x,
                   model = g[[1]]$fill,
                   ymax = g[[2]]$ymax,
                   ymin = g[[2]]$ymin)
  d2$model <- c("AD", "WT")[match(d2$model, unique(d2$model))]
  
  label <- as.data.frame(table(d1$model))
  label <- paste0(label$Var1, " (n=", label$Freq, ")")
  
  ggplot(mapping = aes(weeks_old, Ratio, group = model)) +
    geom_ribbon(aes(ymax = ymax, ymin = ymin, fill = model), 
                d2, alpha = 0.15) +
    geom_line(aes(color = model), d2, size = 1.25) +
    geom_point(aes(color = model), d1, size = 1) +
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








