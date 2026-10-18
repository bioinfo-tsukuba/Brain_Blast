library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyverse)
library(ggrepel)
library(tidygraph)
library(ggraph)
library(ggrastr)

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
    labs(x = x_lab, y = "# of GSMs",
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



# CMA (CellMarkerAccordion) cell-type annotation
# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
class_levels <- c("EN", "IN", "OPC", "AST", "MG", "ODC", "VC")
class_colors <- setNames(c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00"), class_levels)
class_colors_other <- c(class_colors, Others = "gray95")

# total cell # per assigned cell type (with other / Unknown)
# x axis: Cell Ontology ID, bar: abbreviated cell type name
abbr <- read.csv(paste0("data/original_data/", sub.project, "/2_CMA_celltype_with_abbr_name.csv"))
df_ct <- read.csv(paste0("data/figure_data/", sub.project, "/2_celltype_cell_count.csv")) %>%
  left_join(abbr %>% select(assigned_CL_ID = CL_ID, abbr_name), by = "assigned_CL_ID") %>%
  mutate(assigned_CL_ID = ifelse(is.na(assigned_CL_ID) | assigned_CL_ID == "", assigned_cell_type, assigned_CL_ID),
         abbr_name = ifelse(is.na(abbr_name), assigned_cell_type, abbr_name),
         class_label = factor(class_label, names(class_colors_other)),
         label = paste0(abbr_name, " (", format(n_cells, big.mark = ",", trim = TRUE), ")"))
g1 <- ggplot(df_ct, aes(reorder(assigned_CL_ID, -n_cells), n_cells, fill = class_label)) +
  geom_col(color = "gray10", alpha = 0.75) +
  geom_text(aes(y = 3e4, label = label), angle = 90, hjust = 0, vjust = 0.5, size = 3) +
  scale_fill_manual(values = class_colors_other) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)), 
                     breaks = c(0, 5e5,1e6,15e5),
                     labels = c(0, "0.5M", "1M", "1.5M")) +
  theme_classic(base_size = 16) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = c(0.5, 1), legend.justification = c(0.5, 0.75), legend.direction = "horizontal",
        legend.title = element_blank(), legend.background = element_rect(fill = NA)) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(x = "Cell Ontology ID", y = "Total cell #")

# class composition (donut)
df_cl <- read.csv(paste0("data/figure_data/", sub.project, "/2_class_cell_count.csv")) %>%
  mutate(class_label = factor(class_label, names(class_colors_other))) %>%
  arrange(desc(class_label)) %>%
  mutate(pos = n_cells / 2 + cumsum(c(0, head(n_cells, -1))),
         label = paste0(class_label, "\n", round(pct, 1), "%"))
total_ncell <- sum(df_cl$n_cells) # 12495151
sum(df_cl$n_cells[df_cl$class_label != "Others"]) # 10,347,414
g2 <- ggplot(df_cl) +
  geom_col(aes(1, n_cells, fill = class_label), color = "white", alpha = 0.75) +
  annotate("text", 0, 0, label = paste0("Total cell #\n", format(total_ncell, big.mark = ",")), size = 5) +
  geom_text(aes(1.8, pos, label = label), lineheight = 0.9) +
  scale_fill_manual(values = class_colors_other) +
  coord_polar(theta = "y") + scale_y_reverse() + theme_void(base_size = 16) +
  theme(plot.margin = margin(0, 0, 0, 0, "lines"), legend.position = "none")


# median nUMI / proportion per class, and class composition of samples ranked by cell #
df_qc <- read.csv(paste0("data/figure_data/", sub.project, "/2_class_umi_proportion_per_sample.csv")) %>%
  mutate(class_label = factor(class_label, class_levels))
n_qc <- df_qc %>% group_by(class_label) %>%
  summarise(n = format(n_distinct(sample), big.mark = ","), y = max(nUMI_median) * 1.2)
set.seed(42)
g_umi <- ggplot(df_qc, aes(class_label, nUMI_median)) +
  geom_jitter(aes(color = class_label), width = 0.25, size = 0.25, alpha = 0.5) +
  geom_boxplot(outlier.shape = NA, alpha = 0, linewidth = 0.75) +
  geom_text(aes(class_label, y, label = n), data = n_qc, size = 3, angle = 45) +
  scale_color_manual(values = class_colors) +
  scale_y_log10(breaks = c(100, 300, 1000, 3000, 10000, 30000, 100000),
                labels = c(100, 300, "1K", "3K", "10K", "30K", "100K"),
                expand = expansion(mult = c(0, 0.1))) +
  theme_minimal(base_size = 16) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
  labs(x = "Celltype", y = "Median nUMI per   \nGSM (log scale)")

# proportion / composition: only samples containing all 7 classes
df_all <- df_qc %>% filter(has_all_classes)
N <- n_distinct(df_all$sample)
set.seed(42)
g_prop <- ggplot(df_all, aes(class_label, proportion)) +
  geom_jitter(aes(color = class_label), width = 0.25, size = 0.25, alpha = 0.5) +
  geom_boxplot(outlier.shape = NA, alpha = 0, linewidth = 0.75) +
  scale_color_manual(values = class_colors) +
  scale_y_log10(breaks = c(0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 0.9), labels = scales::label_percent(accuracy = 0.1)) +
  theme_minimal(base_size = 16) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
  labs(x = "Celltype", y = "Proportion per\nGSM (log scale)")

sample_order <- df_all %>% distinct(sample, n_cells_main) %>% arrange(-n_cells_main)
df_all$sample <- factor(df_all$sample, sample_order$sample)
sample_order$sample <- factor(sample_order$sample, sample_order$sample)
g_bar <- ggplot(df_all, aes(sample, proportion, fill = class_label)) +
  geom_col(width = 1) +
  scale_fill_manual(values = class_colors) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), labels = scales::label_percent(accuracy = 1)) +
  theme_minimal(base_size = 16) + theme(axis.text.x = element_blank(), panel.grid = element_blank()) +
  labs(x = paste0(N, " GSMs ordered by ranked cell #"), y = "Proportion", fill = "Celltype")
g_count <- ggplot(sample_order, aes(sample, n_cells_main, group = 1)) +
  geom_line(linewidth = 0.75) +
  scale_y_log10(breaks = c(1000,30000), labels = c("1K", "30K")) +
  theme_minimal(base_size = 16) + theme(axis.text.x = element_blank(), axis.title.x = element_blank(), panel.grid = element_blank()) +
  labs(y = "Cell #")

g0 <- (g_prop | ((g_count / g_bar) + plot_layout(heights = c(1,1.75))))

p <- (((wrap_elements(full = g2) | g1) + plot_layout(widths = c(1, 3))) /
    ((wrap_elements(full = g_umi) | wrap_elements(full = g0)) + plot_layout(widths = c(1, 2.5))))  +
  plot_layout(heights = c(1,1.3)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave("figure/2_ddqc_scrublet_CMA/3_CMA_result.png", p, width = 11, height = 7)
# ggsave("figure/2_ddqc_scrublet_CMA/3_CMA_result.pdf", p, width = 11, height = 7)



# CMA score in identified class (row) x target class (column) / marker gene expression
df_score <- read.csv(paste0("data/figure_data/", sub.project, "/2_cma_score_per_sample.csv")) %>%
  mutate(identified_label = factor(identified_label, class_levels), target_label = factor(target_label, class_levels))
n_score <- df_score %>% group_by(identified_label) %>% summarise(n = n_distinct(sample))
# y breaks per row = round(min), round(max); blank points make sure the rounded values are inside the limits
score_range <- df_score %>% group_by(identified_label) %>%
  summarise(score = round(range(score)), .groups = "drop")
score_breaks <- function(l) { d <- diff(l) / 1.1; round(c(l[1] + 0.05 * d, l[2] - 0.05 * d)) }
set.seed(42)
g_score <- ggplot(df_score, aes(y = score, fill = identified_label)) +
  geom_hline(yintercept = 0, linewidth = 0.5, color = "gray30") +
  geom_jitter(aes(0.8), width = 0.15, size = 0.05, alpha = 0.5) +
  geom_violin(aes(0.3), scale = "width", linewidth = 0.1, width = 0.5) +
  geom_blank(aes(0.3, score), data = score_range, inherit.aes = FALSE) +
  scale_y_continuous(breaks = score_breaks) +
  scale_fill_manual(values = class_colors, labels = setNames(paste0(n_score$identified_label, "\nn=", n_score$n), n_score$identified_label)) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2)), position = "top") +
  facet_grid(identified_label ~ target_label, scales = "free_y", switch = "y") +
  theme_classic(base_size = 16) + theme(legend.title = element_blank()) +
  theme(axis.text.x = element_blank(), axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        strip.placement = "outside", strip.background = element_rect(color = NA), legend.position = "top",
        legend.key.size = unit(0.8, "lines"), legend.text = element_text(size = 11.5),
        legend.margin = margin(0, 0, 0, 0)) +
  # narrow gap between legend keys (legend.key.spacing.x exists only in ggplot2 >= 3.5.0)
  (if (packageVersion("ggplot2") >= "3.5.0") theme(legend.key.spacing.x = unit(2, "pt")) else theme(legend.spacing.x = unit(2, "pt"))) +
  labs(x = "Target celltype", y = "CMA score in identified celltype", fill = "Celltype")

# mean log-normalized expression of top 5 markers per class (median is 0 for most sample x gene)
df_marker <- read.csv(paste0("data/figure_data/", sub.project, "/2_marker_expression_per_sample.csv")) %>%
  filter(!is.na(mean)) %>%
  mutate(class_label = factor(class_label, class_levels), marker_label = factor(marker_label, class_levels))
n_marker <- df_marker %>% group_by(class_label, gene) %>% summarise(n = n_distinct(sample), .groups = "drop") %>%
  group_by(class_label) %>% summarise(n = paste0(min(n), "~", max(n)))
g_marker <- ggplot(df_marker, aes(reorder(gene, marker_rank), mean, fill = class_label)) +
  geom_violin(scale = "width", linewidth = 0.1) +
  scale_fill_manual(values = class_colors, labels = setNames(paste0(n_marker$class_label, "\nn=", n_marker$n), n_marker$class_label)) +
  facet_grid(class_label ~ marker_label, scales = "free_x", space = "free_x", switch = "y") +
  theme_minimal(base_size = 16) + scale_y_continuous(breaks = c(0,6)) + theme(legend.title = element_blank()) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8), 
        axis.title.x.bottom = element_blank(),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        axis.text.x.top = element_blank(), axis.ticks.x.top = element_blank(),
        strip.placement = "outside", legend.position = "top",
        legend.key.size = unit(0.8, "lines"), legend.text = element_text(size = 11.5),
        legend.margin = margin(0, 0, 0, 0)) +
  # narrow gap between legend keys (legend.key.spacing.x exists only in ggplot2 >= 3.5.0)
  (if (packageVersion("ggplot2") >= "3.5.0") theme(legend.key.spacing.x = unit(2, "pt")) else theme(legend.spacing.x = unit(2, "pt"))) +
  guides(x.sec = guide_axis(title = "Marker genes of")) +
  labs(y = "Mean normalized count", fill = "Celltype")


p <- (g_score | g_marker) +
  plot_layout(widths = c(1, 1.2)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave("figure/2_ddqc_scrublet_CMA/4_CMA_sanity_check.png", p, width = 11, height = 7)
# ggsave("figure/2_ddqc_scrublet_CMA/4_CMA_sanity_check.pdf", p, width = 11, height = 6)




# UMAP (PCA / scVI) and LISI mixing score per covariate
class_levels <- c("EN", "IN", "OPC", "AST", "MG", "ODC", "VC")
class_colors <- setNames(c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00"), class_levels)
class_colors_other <- c(class_colors, Others = "gray95")
abbr <- read.csv(paste0("data/original_data/", sub.project, "/2_CMA_celltype_with_abbr_name.csv"))
region_colors <- c(CTX = "orange", HIP = "lightblue", Both = "gray50")
scsn_colors <- c(sc = "#E69F00", sn = "#0072B2")
age_levels <- c("Embryonic", "Postnatal", "Adolescent", "Adult", "Middle aged", "Aged")
age_colors <- c(setNames(viridisLite::viridis(length(age_levels), option = "H", begin = 0, end = 0.85),
                         age_levels), Unknown = "gray80")
sex_colors <- c(Female = "pink", Male = "skyblue", Mix = "lightgreen", Unknown = "gray80")
model_colors <- c(WT = "#00bfc4", AD = "#f8766d")
class_map <- c(exc = "EN", inh = "IN", opc = "OPC", ast = "AST", mg = "MG", odc = "ODC", vascular = "VC", other = "Others")

df <- read.csv("data/figure_data/2_ddqc_scrublet_CMA/AT_LOTKA_s2_3_1_umap.csv")
df$Mesoregion_std <- "Both"
df$Mesoregion_std[df$Mesoregion == "Cortex"] <- "CTX"
df$Mesoregion_std[df$Mesoregion == "Hippocampus"] <- "HIP"
# reference 
# 1. The Jackson Laboratory (2017), When are mice considered old? — Mature adult 3–6か月、Middle-aged 10–14か月、Old 18–24か月を明示。
# 2. AFAR, Guidelines for Aging Rodent Research — 成熟成体は通常3–6か月であり、老化研究では複数年齢の解析が望ましいと説明。
# 3. Linking mPFC circuit maturation to the developmental regulation of emotional memory and cognitive flexibility (eLife, 2021) — 神経発達に着目したjuvenile、adolescent、young adulthoodの年齢区分。
# また、Does age matter? The impact of rodent age on study outcomes (2017) は、研究によってAdultの定義が6–20週と大きく異なることを指摘しています。
age_num <- suppressWarnings(as.numeric(df$Age)) # weeks, "Unknown" -> NA
df$Age_std <- as.character(cut(age_num, breaks = c(-Inf, 0, 4, 9, 44, 78, Inf), labels = age_levels, right = FALSE))
df$Age_std[is.na(df$Age_std)] <- "Unknown"
df$Age_std <- factor(df$Age_std, names(age_colors))
df$Sex <- factor(df$Sex, names(sex_colors))
df$Mesoregion_std <- factor(df$Mesoregion_std, names(region_colors))
df$Model <- factor(df$Model, names(model_colors))

# cell type: abbreviated name, colored by shades of its class color
ct_df <- df %>% distinct(cell_type, CL_ID, class) %>%
  left_join(abbr %>% distinct(CL_ID, abbr_name), by = "CL_ID") %>%
  mutate(abbr_name = ifelse(is.na(abbr_name), cell_type, abbr_name),
         class_label = factor(ifelse(class %in% names(class_map), class_map[class], "Unknown"), c(names(class_colors_other), "Unknown"))) %>%
  arrange(class_label, abbr_name)
ct_colors <- ct_df %>% distinct(class_label, abbr_name) %>% group_by(class_label) %>%
  mutate(color = if (class_label[1] == "Unknown") "gray90" else if (class_label[1] == "Others") colorRampPalette(c("gray30", "gray70"))(n()) else
    colorRampPalette(c(colorspace::darken(class_colors[as.character(class_label[1])], 0.4),
                       colorspace::lighten(class_colors[as.character(class_label[1])], 0.4)))(n())) %>%
  ungroup() %>% { setNames(.$color, .$abbr_name) }
df$cell_type_abbr <- factor(ct_df$abbr_name[match(df$cell_type, ct_df$cell_type)], names(ct_colors))

# GSM / GSE: too many to color, highlight randomly selected ones on top of gray background
# GSM here = "sample" (same unit as LISI; GSM5629160 is split into multiple samples)
n_highlight <- 12
highlight_colors <- RColorBrewer::brewer.pal(n_highlight, "Paired")
set.seed(42)
hl_sample <- sample(unique(df$sample), n_highlight)
hl_gse <- sample(unique(df$GSE), n_highlight)
df$sample_hl <- factor(ifelse(df$sample %in% hl_sample, df$sample, "Others"), c(hl_sample, "Others"))
df$GSE_hl <- factor(ifelse(df$GSE %in% hl_gse, df$GSE, "Others"), c(hl_gse, "Others"))

length(unique(df$GSM)) # 1851
nrow(df) # 198,325

head(df, 2)
# cell_id     sample        GSM       GSE cluster                                                   cell_type      CL_ID    class scsn
# 4801 GSM4147273:AAAGCAATCGTGGGAA GSM4147273 GSM4147273 GSE139842       0 L6 corticothalamic-projecting glutamatergic cortical neuron CL:4023042      exc   sc
# 4802 GSM4147273:AACACGTGTACTCTCC GSM4147273 GSM4147273 GSE139842       5                         vascular leptomeningeal cell (Mmus) CL:4023056 vascular   sc
# Mesoregion    Sex Model     Age umap_pca_1 umap_pca_2 umap_scvi_1 umap_scvi_2 Mesoregion_std Age_std
# 4801     Cortex Female    WT Unknown     0.9224     9.2475     14.2470      3.1682            CTX Unknown
# 4802     Cortex Female    WT Unknown     7.1591     6.2914      3.1286      1.2228            CTX Unknown

# column in df to color, LISI covariate name, row title, colors, gray (background) levels
covs <- list(
  list(col = "sample_hl",      lisi = "sample",     title = "GSM",        colors = c(setNames(highlight_colors, hl_sample), Others = "gray90"), bg = "Others"),
  list(col = "GSE_hl",         lisi = "GSE",        title = "GSE",        colors = c(setNames(highlight_colors, hl_gse), Others = "gray90"), bg = "Others"),
  list(col = "cell_type_abbr", lisi = "CL_ID",      title = "Cell type",  colors = ct_colors, bg = "Unknown"),
  list(col = "scsn",           lisi = "scsn",       title = "sc/sn",      colors = scsn_colors, bg = NULL),
  list(col = "Mesoregion_std", lisi = "Mesoregion", title = "Mesoregion", colors = region_colors, bg = NULL),
  list(col = "Sex",            lisi = "Sex",        title = "Sex",        colors = sex_colors, bg = "Unknown"),
  list(col = "Age_std",        lisi = "Age_std",    title = "Age",        colors = age_colors, bg = "Unknown"),
  list(col = "Model",          lisi = "Model",      title = "Model",      colors = model_colors, bg = NULL)
)

set.seed(42)
df <- df[sample(nrow(df)), ] # random drawing order so that no group is hidden behind another

# UMAP axis arrows at the bottom-left corner
umap_axis <- function(d, x, y, lab) {
  rx <- range(d[[x]]); ry <- range(d[[y]]); len <- 0.2
  x0 <- rx[1] - 0.02 * diff(rx); y0 <- ry[1] - 0.02 * diff(ry)
  list(annotate("segment", x = x0, y = y0, xend = x0 + len * diff(rx), yend = y0, linewidth = 0.3,
                arrow = arrow(length = unit(0.2, "lines"), type = "closed")),
       annotate("segment", x = x0, y = y0, xend = x0, yend = y0 + len * diff(ry), linewidth = 0.3,
                arrow = arrow(length = unit(0.2, "lines"), type = "closed")),
       annotate("text", x = x0, y = y0 - 0.04 * diff(ry), label = paste0(lab, "UMAP1"), hjust = 0, vjust = 1, size = 3.5),
       annotate("text", x = x0 - 0.04 * diff(rx), y = y0, label = paste0(lab, "UMAP2"), angle = 90, hjust = 0, vjust = 0, size = 3.5))
}
plot_umap <- function(cv, emb) {
  x <- paste0("umap_", emb, "_1"); y <- paste0("umap_", emb, "_2")
  d_bg <- df[df[[cv$col]] %in% cv$bg, ]; d_fg <- df[!df[[cv$col]] %in% cv$bg, ]
  hl <- cv$col %in% c("sample_hl", "GSE_hl") # highlighted cells are few: bigger and opaque
  n <- length(cv$colors)
  ggplot(mapping = aes(.data[[x]], .data[[y]], color = .data[[cv$col]])) +
    geom_point_rast(data = d_bg, size = 0.1, alpha = 0.1, raster.dpi = 300) +
    geom_point_rast(data = d_fg, size = ifelse(hl, 0.3, 0.1), alpha = ifelse(hl, 0.8, 0.1), raster.dpi = 300) +
    umap_axis(df, x, y, ifelse(emb == "pca", "PCA-", "scVI-")) +
    scale_color_manual(values = cv$colors, drop = FALSE, name = NULL) +
    guides(color = if (hl) "none" else guide_legend(override.aes = list(size = 3, alpha = 1), ncol = min(n, 4), byrow = TRUE)) +
    coord_fixed(clip = "off") + # clip off: keep axis labels outside the data range
    theme_void(base_size = 16) +
    theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0),
          plot.margin = margin(0, 0, 12, 12), # only room for the axis labels (bottom, left)
          legend.text = element_text(size = ifelse(n > 8, 10, 12)), legend.key.size = unit(ifelse(n > 8, 0.6, 0.8), "lines"))
}

# mixing score median (point) and IQR (error bar) per class and all cells, PCA vs scVI
emb_colors <- c(PCA = "gray80", scVI = "gray30")
df_lisi <- read.csv("data/figure_data/2_ddqc_scrublet_CMA/AT_LOTKA_s2_3_2_lisi_summary.csv") %>%
  mutate(embedding = factor(c(pca = "PCA", scvi = "scVI")[embedding], names(emb_colors)),
         stratum_label = factor(ifelse(stratum == "ALL", "All", class_map[stratum]), c(class_levels, "All")))
plot_mixing <- function(cv) {
  # cell type in OPC/AST/ODC has only one value, but neighbours are searched in all labelled cells so LISI is slightly > 1
  d <- df_lisi %>% filter(covariate == cv$lisi)
  dodge <- position_dodge(width = 0.6)
  ggplot(d, aes(stratum_label, mixing_score_median, color = embedding)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.3) +
    geom_errorbar(aes(ymin = mixing_score_q25, ymax = mixing_score_q75), position = dodge, width = 0.1) +
    geom_point(position = dodge, size = 2) +
    scale_color_manual(values = emb_colors, name = NULL) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "Mixing score") +
    theme_classic(base_size = 16) +
    theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), axis.text.x = element_text(angle = 45, hjust = 1)) +
    # cell type differs from other covariates in how neighbours are searched (title is drawn above the legend)
    (if (cv$lisi == "CL_ID") list(labs(title = "\nNeighbours searched in all\nlabelled cells (other covariates:\nwithin class)\nLower = cell types kept separate\n"),
                                  theme(plot.title = element_text(size = 12, lineheight = 0.9, vjust = 0.5))))
}

plot_row <- function(cv) {
  title <- wrap_elements(full = grid::textGrob(cv$title, rot = 90, gp = grid::gpar(fontsize = 18, fontface = "bold")))
  # UMAP legend is collected above the two UMAPs
  umaps <- (plot_umap(cv, "pca") | plot_spacer() | plot_umap(cv, "scvi")) +
    plot_layout(widths = c(1, 0.1, 1), guides = "collect") & theme(legend.position = "top")
  wrap_elements(full = (title | umaps | wrap_elements(full = plot_mixing(cv))) + plot_layout(widths = c(0.15, 2, 1)))
}
covs <- lapply(covs, function(cv) { if (cv$col %in% c("sample_hl", "GSE_hl")) cv$title <- paste0(cv$title, " (", n_highlight, " random)"); cv })
rows <- lapply(covs, plot_row)

# split into 4 figures (2 rows each) as saving one big figure is slow
# heights: UMAP (height/width ~1.1) fills its cell, plus room for its legend (cell type legend is 6 lines)
fig_rows <- list(1:2, 3:4, 5:6, 7:8) # GSM/GSE, cell type/sc-sn, mesoregion/sex, age/model
fig_heights <- list(c(1, 1), c(1.4, 1.05), c(1.05, 1.05), c(1.1, 1.05))
for (i in seq_along(fig_rows)) {
  p <- wrap_plots(rows[fig_rows[[i]]], ncol = 1, heights = fig_heights[[i]]) + plot_annotation(tag_levels = "a") & tag_theme # a, b per row
  h <- 3.5 * sum(fig_heights[[i]])
  ggsave(paste0("figure/2_ddqc_scrublet_CMA/5_umap_lisi_", i, ".png"), p, width = 11, height = h)
  print(i)
  # ggsave(paste0("figure/2_ddqc_scrublet_CMA/5_umap_lisi_", i, ".pdf"), p, width = 11, height = h)
}



# mixing score と expected の意味
{
# 
# LISIは、細胞1つごとに「近傍がいくつの値で構成されているか」を表す数です。近傍は30個程度(perplexity 30)を重み付きで数えます。
# - 近傍が全部同じ値なら LISI = 1 です。
# - 2つの値が半々なら 2、4つの値が均等なら 4 になります。
# 
# ただし、LISI の生の値は共変量どうしで比べられません。理由は2つあります。
# - 上限が値の数で決まる: scsn は sc/sn の2値しかないので最大でも 2 です。一方 sample は1,985値ありますが、近傍は30個程度しか見ていないので、最大でも約30にしかなりません。
# - 細胞数の偏り: WT 76% / AD 24% のように偏っていると、完全にランダムに混ざっても LISI は 2 に届きません。
# 
# そこで expected(ランダムに混ざった場合の LISI)を基準にします。
# - 作り方は、その class 内でラベル(例: sample)だけを細胞間でシャッフルし、近傍と重みは同じまま LISI を計算し直します。その中央値が expected です。
# - 「埋め込みに sample の情報がまったくなかったら LISI はこの値になる」という、実際に到達しうる上限の目安です。
# - 細胞数の割合から計算する理論値は CSV の composition_inv_simpson 列に残しています。ただし sample では約1,984 になり、LISI が届く値ではないので基準には使っていません。
# 
# mixing score = (LISI − 1) / (expected − 1) です。
# - 0: 近傍が自分と同じ値ばかりで、完全に分離しています。
# - 1: ランダム並みに混ざっています。
# - 1より大きい: ランダム以上に混ざっていることを意味します。2値で偏りのある Model では起こりえます。
# 
# 例として、全細胞の scVI での Age_std は LISI 中央値 2.0、expected 2.98 で、score は約 0.5 です。
# 
# 読み方の注意です。sample・GSE・scsn は 1 に近いほど統合がうまくいっています。Model・Age・Sex・Mesoregion は生物学的な差なので、1 にならないのが自然です。さらにこれらは GSE とかなり重なっているので、記述的な指標として見てください。
}


class_map <- c(exc = "EN", inh = "IN", opc = "OPC", ast = "AST", mg = "MG", odc = "ODC", vascular = "VC", other = "Others")
df <- read.csv("data/figure_data/2_ddqc_scrublet_CMA/AT_LOTKA_s2_3_3_umap.csv")
set.seed(42)
df <- df[sample(nrow(df)), ]
df$Celltype <- class_map[df$class]
df$Celltype <- factor(df$Celltype, class_map)
df_lisi <- read.csv("data/figure_data/2_ddqc_scrublet_CMA/AT_LOTKA_s2_3_3_lisi_summary.csv")
df_lisi <- df_lisi %>% filter(embedding == "scvi_class", covariate %in% c("sample", "Model"), stratum == "class_all")
df_lisi$Celltype <- class_map[df_lisi$class]
df_lisi$Celltype <- factor(df_lisi$Celltype, class_map)

g1 <- ggplot(subset(df, Celltype %in% class_map[1:4]), 
             aes(umap_scvi_1, umap_scvi_2, color = Model)) + geom_point(size = 0.1) + 
  facet_wrap(~Celltype, scales = "free", nrow = 1) + theme_void(base_size = 16) +
  theme(legend.position = "") + labs(tag = "a") + tag_theme
g1_lg <- ggplot() + 
  geom_point(aes(1,1:2,color = c("a", "b"))) +
  geom_text(aes(1.15, 3, label = "Model"), size = 5) +
  geom_text(aes(1.3, 1:2, label = c("AD", "WT"))) +
  theme_void() + theme(legend.position = "") + xlim(0.5, 1.75) + ylim(-1,4)
g1 <- (g1 | g1_lg) + plot_layout(widths = c(5,1))
g2 <- ggplot(subset(df, Celltype %in% class_map[5:7]), 
             aes(umap_scvi_1, umap_scvi_2, color = Model)) + geom_point(size = 0.1) + 
  facet_wrap(~Celltype, scales = "free", nrow = 1) + theme_void(base_size = 16) +
  theme(legend.position = "")

g3 <- ggplot(df_lisi) +
  geom_point(aes(as.numeric(Celltype) - 0.1, mixing_score_median, color = covariate)) +
  geom_path(aes(as.numeric(Celltype) + 0.1, mixing_score_median, group = Celltype),
            arrow = arrow(length = unit(0.5, "lines")), linewidth = 0.5) +
  scale_x_continuous(breaks = 1:8, labels = class_map, name = "Celltype") +
  scale_color_manual(values = c("#E69F00", "#0072B2"), name = NULL, labels = c("Model", "GSM")) +
  theme_minimal(base_size = 16) + 
  theme(panel.grid.minor.x = element_blank(), 
        legend.box.background = element_rect(fill = "white", color = NA), legend.position = "top",
        legend.box.spacing = unit(0, "lines")) +
  ylab("\nMixing score") + labs(tag = "b") + tag_theme

p <- (g1 / ((g2 | wrap_elements(full = g3) | plot_spacer()) + plot_layout(widths = c(1.7,0.925, 0.05))))

ggsave("figure/2_ddqc_scrublet_CMA/6_mixing_score.png", p, width = 11, height = 5.5)
# ggsave("figure/2_ddqc_scrublet_CMA/1_sex_scsn_brief_validation.pdf", p, width = 11, height = 6)
