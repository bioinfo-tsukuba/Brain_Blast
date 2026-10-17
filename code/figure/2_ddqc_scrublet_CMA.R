library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyverse)
library(ggrepel)
library(tidygraph)
library(ggraph)

setwd("~/Projects/Brain_Blast")
source("code/function/figure_function.R")
sub.project <- "2_ddqc_scrublet_CMA"


df1 <- read.csv(paste0("data/figure_data/", sub.project, "/1_cell_count_per_sample.csv"))
df2 <- read.csv(paste0("data/figure_data/", sub.project, "/1_cell_count_total.csv"))

stage_levels <- c("original", "cell_calling", "ddqc", "scrublet")
stage_labels <- c("Original\n(est.)", "Cell\ncalling", "ddqc", "Scrublet")
df1$stage <- factor(df1$stage, levels = stage_levels)
df2$stage <- factor(df2$stage, levels = stage_levels)
df2
# stage   n_cells pct_of_original
# 1     original 551461253      100.000000
# 2 cell_calling  16030128        2.906846
# 3         ddqc  12857149        2.331469
# 4     scrublet  12495151        2.265826
# per-sample cell # (log scale) with total cell # labeled above each box
left_min <- 1
left_max <- 7.5
df2 <- df2 %>% mutate(label = paste0("Total\n", round(n_cells / 1e6, 1), "M"))
g1 <- ggplot(df1, aes(stage, n_cells)) +
  geom_boxplot(outlier.size = 0.25, outlier.alpha = 0.3, width = 0.6) +
  geom_text(aes(stage, 10^c(7.75,6.25,6.25,6.25), label = label), data = df2, size = 3.5, vjust = 1.2, lineheight = 0.85) +
  scale_x_discrete(labels = stage_labels) +
  scale_y_log10(breaks = 10^(1:7), labels = c("10", "100", "1K", "10K", "100K", "1M", "10M"),
                limits = 10^c(left_min, left_max+0.5), expand = expansion(mult = 0)) +
  labs(x = NULL, y = "\nCell # / sample\n(log scale)") +
  theme_minimal(base_size = 16) +
  theme(axis.text.x = element_text(size = 12), panel.grid.minor = element_blank())


df_sex <- read.csv("data/figure_data/2_ddqc_scrublet_CMA/AT_LOTKA_s2_2_1_sex_summary.csv")
df_sex$Sex[df_sex$GSM %in% c("GSM000003", "GSM000004")] <- "Mix" # as it's mixed
mean_mix <- df_sex$Y_X_ratio_feature_count[df_sex$Sex == "Mix"] |> mean()
sus_df_sex <- subset(df_sex, (Sex == "Female" & Y_X_ratio_feature_count > mean_mix) | (Sex == "Male" & Y_X_ratio_feature_count < mean_mix))
sex_evidence <- list(`Sex info. in GEO` = c("GSM4557212", "GSM4624684", "GSM4874353", "GSM9380801", "GSM6243491", "GSM6243493", "GSM6659280", "GSM6910759",
                                            "GSM4874354", "GSM4874355", "GSM4874356", "GSM4874357", "GSM4874358", "GSM4987002", "GSM4987006", "GSM5839807",
                                            "GSM5839808", "GSM5839809", "GSM5839813", "GSM5839814", "GSM5839815", "GSM5839819", "GSM5839820", "GSM6243490",
                                            "GSM6243492", "GSM7031398", "GSM7031399", "GSM7932622", "GSM7932624", "GSM7932630", "GSM8187373", "GSM9142689",
                                            "GSM8326355", "GSM8326356", "GSM8489342", "GSM8667508", "GSM9380799", "GSM9380800"),
                     `Sex info. in paper` = c("GSM5629160_1","GSM5629160_4","GSM5629160_7","GSM5629160_10","GSM5629160_13","GSM5629160_16","GSM5629167_2",
                                              "GSM8824187", "GSM8824188", "GSM9140864", "GSM9720180"))
setdiff(sus_df_sex$GSM, unlist(sex_evidence))
# character(0)
sex_colors <- c(Female = "pink", Male = "skyblue", Mix = "lightgreen", Unknown = "gray80")
plot_df <- df_sex %>% filter(!is.na(Y_X_ratio_feature_count)) %>%
  group_by(GSM, Sex) %>% summarise(Y_X_ratio_feature_count = first(Y_X_ratio_feature_count), .groups = "drop")
sus_plot_df <- plot_df %>% filter(GSM %in% sus_df_sex$GSM)
full_n <- plot_df %>% count(Sex) %>% mutate(label = paste0(Sex, "\n(", n, ")"))
# Chr.X and Y genes were curated using biomaRt
# for each cell, calculate # of Chromosomes.X or Y genes that exceed 0 mapped read count
# compute mean of them per GSM then compute the ratio of Y over X
# 1 unknown sex GSM was removed as it showed neither detected count in Chr.X nor Chr.Y

t.test(plot_df$Y_X_ratio_feature_count[plot_df$Sex == "Female"], plot_df$Y_X_ratio_feature_count[plot_df$Sex == "Male"])$p.value # 0
t.test(plot_df$Y_X_ratio_feature_count[plot_df$Sex == "Mix"], plot_df$Y_X_ratio_feature_count[plot_df$Sex == "Male"])$p.value # 2.171873e-57
t.test(plot_df$Y_X_ratio_feature_count[plot_df$Sex == "Female"], plot_df$Y_X_ratio_feature_count[plot_df$Sex == "Male"])$p.value # 0

g2 <- ggplot(plot_df, aes(Sex, Y_X_ratio_feature_count)) + 
  geom_violin(aes(color = Sex), scale = "width") +
  geom_jitter(aes(color = Sex), width = 0.25, size = 0.25) +
  
  geom_path(aes(x,y),data.frame(x=c(1.05,1.95),y=0.0475),color="black") +
  geom_text(aes(x,y,label=label),data.frame(x=1.5,y=0.0475 * 1.05,label="***"),color="black") +
  geom_path(aes(x,y),data.frame(x=1:3,y=0.055),color="black") +
  geom_text(aes(x,y,label=label),data.frame(x=2,y=0.055 * 1.05,label="***"),color="black") +
  geom_path(aes(x,y),data.frame(x=c(2.05,2.95),y=0.0475),color="black") +
  geom_text(aes(x,y,label=label),data.frame(x=2.5,y=0.0475 * 1.05,label="***"),color="black") +
  
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  scale_color_manual(values = sex_colors, breaks = as.character(full_n$Sex), labels = full_n$label, name = "Sex (# of GSMs)") + 
  scale_x_discrete(labels = full_n$label) + ylim(-0.0001, 0.06) +
  labs(y = "\nChr.Y/Chr.X gene # ratio", x = "Sex (# of GSMs)") +
  theme_minimal(base_size = 16) + theme(legend.position = "")
sus_plot_df <- plot_df %>% filter(GSM %in% sus_df_sex$GSM) %>%
  mutate(Evidence = case_when(GSM %in% sex_evidence[["Sex info. in GEO"]] ~ "Sex info. in GEO",
                              GSM %in% sex_evidence[["Sex info. in paper"]] ~ "Sex info. in paper",
                              TRUE ~ "No evidence"))
sus_n <- sus_plot_df %>% count(Sex) %>% mutate(label = paste0(Sex, "\n(", n, ")"))
non_sus_plot_df <- plot_df %>% filter(Sex %in% c("Female", "Male"), !GSM %in% sus_df_sex$GSM)
g3 <- ggplot() +
  geom_hline(yintercept = mean_mix, linetype = "dashed", color = "gray50") +
  geom_jitter(aes(Sex, Y_X_ratio_feature_count, size = "Non-suspect"), data = non_sus_plot_df, color = "gray70", width = 0.25) +
  geom_jitter(aes(Sex, Y_X_ratio_feature_count, color = Evidence, size = "Suspect"), data = sus_plot_df, width = 0.25) +
  scale_size_manual(values = c("Non-suspect" = 0.25, "Suspect" = 1), breaks = c("Suspect", "Non-suspect")) +
  scale_color_manual(values = c("Sex info. in GEO" = "black", "Sex info. in paper" = "red", "No evidence" = "gray40"),
                     labels = c("Sex info. in GEO" = "in GEO", "Sex info. in paper" = "in paper", "No evidence" = "No evidence")) +
  scale_x_discrete(labels = setNames(sus_n$label, sus_n$Sex)) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)),
         size = guide_legend(override.aes = list(color = "gray40"))) +
  labs(x = "Sex (# of GSMs)", y = "\nChr.Y/Chr.X gene # ratio", color = "Evidence", size = "Our sex\nannotation") +
  theme_minimal(base_size = 16)



df_scsn <- read.csv("data/figure_data/2_ddqc_scrublet_CMA/AT_LOTKA_s2_2_1_malat1_neat1_mt_summary.csv")
plot_df_scsn <- df_scsn %>% select(GSM, scsn, Malat1_mean_norm_count, Neat1_mean_norm_count, Mean_mt_percent) %>%
  group_by(GSM, scsn) %>% pivot_longer(-1:-2, names_to = "Gene", values_to = "Value") %>%
  filter(!is.na(Value)) # 111 GSMs were removed in total as it did not contain the targeted genes

plot_df_scsn %>% group_by(Gene) %>% summarise(p = t.test(Value ~ scsn)$p.value)
# Gene                           p
# <chr>                      <dbl>
#   1 Malat1_mean_norm_count 2.59e-128
# 2 Mean_mt_percent        9.14e- 85
# 3 Neat1_mean_norm_count  1.64e-  5

plot_scsn <- function(gene,y,label,nudge_rate=1.05) {
  d <- plot_df_scsn %>% filter(Gene == gene)
  n_df <- d %>% group_by(scsn) %>% summarise(n = length(GSM), label = paste0(unique(scsn), "\n(", n, ")"))
  ggplot(d, aes(scsn, Value, color = scsn)) + geom_violin(position = position_dodge(width = 0.9), scale = "width") +
    geom_jitter(position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.9), size = 0.25) +
    geom_path(aes(x,y),data.frame(x=1:2,y=y,color="sc"),color="black") +
    geom_text(aes(x,y,label=label),data.frame(x=1.5,y=y*nudge_rate,color="sc",label=label),color="black") +
    scale_x_discrete(labels = setNames(n_df$label, n_df$scsn)) +
    labs(x = "sc/sn (# of GSMs)", y = gene) + theme_minimal(base_size = 16) + theme(legend.position = "none")
}
g4 <- plot_scsn("Malat1_mean_norm_count",9,"***") + theme(axis.title.x = element_blank()) + ylim(0, 10) + ylab("\nMalat1 norm. count")
g5 <- plot_scsn("Neat1_mean_norm_count",2.7,"***") + ylim(0, 3) + ylab("Neat1 norm. count")
g6 <- plot_scsn("Mean_mt_percent",54,"***") + theme(axis.title.x = element_blank()) + ylim(0, 60) + ylab("mt rate (%)")

g1 <- g1 + labs(tag = "a") + tag_theme
g4 <- g4 + labs(tag = "b") + tag_theme
g2 <- g2 + labs(tag = "c") + tag_theme
g3 <- g3 + labs(tag = "d") + tag_theme

p <- wrap_elements(full = (g1 | g4 | g5 | g6) + plot_layout(widths = c(2,1,1,1))) /
  ((g2 | g3) + plot_layout(widths = c(2, 1))) + plot_layout(heights = c(1,0.6))

dir.create("figure/2_ddqc_scrublet_CMA", showWarnings = FALSE, recursive = TRUE)
ggsave("figure/2_ddqc_scrublet_CMA/1_sex_scsn_brief_validation.png", p, width = 11, height = 6)
# ggsave("figure/2_ddqc_scrublet_CMA/1_sex_scsn_brief_validation.pdf", p, width = 11, height = 6)



# within-sample QC metric shift: ddqc (fail vs pass) and scrublet (doublet vs singlet)
df_diff <- read.csv(paste0("data/figure_data/", sub.project, "/1_ddqc_scrublet_within_sample_diff.csv")) %>% filter(!is.na(diff))
metric_titles <- c(nGenes = "nGenes", nUMI = "nUMI", pct_mt = "mt rate (%)", pct_ribo = "ribo rate (%)")
plot_diff <- function(step_name, metric_name, comp) {
  d <- df_diff %>% filter(step == step_name, metric == metric_name)
  q <- quantile(d$diff, c(0.005, 0.995))
  d$diff <- pmin(pmax(d$diff, q[1]), q[2]) # clip to 0.5-99.5 percentile
  med <- median(d$diff)
  x_lab <- ifelse(d$diff_type[1] == "log2_ratio", paste0("log2(", comp, ")"), sub("/", " - ", comp))
  ggplot(d, aes(diff)) + geom_histogram(bins = 50, fill = "gray40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
    geom_vline(xintercept = med, color = "red", linewidth = 1) +
    labs(x = x_lab, y = "# of samples",
         title = paste0(metric_titles[metric_name], "\n(median ", sprintf("%.2f", med), ", n=", nrow(d), ")")) +
    theme_minimal(base_size = 16) + theme(plot.title = element_text(size = 12, hjust = 0.5))
}
gd <- lapply(names(metric_titles), function(m) plot_diff("ddqc", m, "fail/pass"))
gs <- lapply(names(metric_titles), function(m) plot_diff("scrublet", m, "doublet/singlet"))
gd[[1]] <- gd[[1]] + labs(tag = "a") + tag_theme
gs[[1]] <- gs[[1]] + labs(tag = "b") + tag_theme
for (i in 2:4) { gd[[i]] <- gd[[i]] + ylab(NULL); gs[[i]] <- gs[[i]] + ylab(NULL) }

p2 <- wrap_plots(gd, nrow = 1) / wrap_plots(gs, nrow = 1)
ggsave("figure/2_ddqc_scrublet_CMA/2_ddqc_scrublet_within_sample_diff.png", p2, width = 11, height = 6)
ggsave("figure/2_ddqc_scrublet_CMA/2_ddqc_scrublet_within_sample_diff.pdf", p2, width = 11, height = 6)
