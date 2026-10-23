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
# 1     original 553258489      100.000000
# 2 cell_calling  16186104        2.925595
# 3         ddqc  12992739        2.348403
# 4     scrublet  12628942        2.282648
# per-sample cell # (log scale) with total cell # labeled above each box
left_min <- 1
left_max <- 7.5
df2 <- df2 %>% mutate(label = paste0(round(n_cells / 1e6, 1), "M"))
g1 <- ggplot(df1, aes(stage, n_cells)) +
  geom_boxplot(outlier.size = 0.25, outlier.alpha = 0.3, width = 0.6) +
  geom_text(aes(stage, 10^c(7,5.5,5.5,5.5), label = label), data = df2, size = 3.5, lineheight = 0.85) +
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
                                              "GSM8824187", "GSM8824188", "GSM9140864", "GSM9720180","GSM5629164_2","GSM5629164_4","GSM5629164_5",
                                              "GSM5629164_6","GSM5629164_7","GSM5629164_8","GSM5629165_2","GSM5629165_3"))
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
t.test(plot_df$Y_X_ratio_feature_count[plot_df$Sex == "Mix"], plot_df$Y_X_ratio_feature_count[plot_df$Sex == "Male"])$p.value # 6.096859e-57
t.test(plot_df$Y_X_ratio_feature_count[plot_df$Sex == "Female"], plot_df$Y_X_ratio_feature_count[plot_df$Sex == "Mix"])$p.value # 3.55889e-29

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
set.seed(42)
g3 <- ggplot() +
  geom_hline(yintercept = mean_mix, linetype = "dashed", color = "gray50") +
  geom_jitter(aes(Sex, Y_X_ratio_feature_count, size = "Non-suspect"), data = non_sus_plot_df, color = "gray70", width = 0.25) +
  geom_jitter(aes(Sex, Y_X_ratio_feature_count, color = Evidence, size = "Suspect"), data = sus_plot_df, width = 0.25) +
  scale_size_manual(values = c("Non-suspect" = 0.25, "Suspect" = 1), breaks = c("Suspect", "Non-suspect")) +
  scale_color_manual(values = c("Sex info. in GEO" = "black", "Sex info. in paper" = "red", "No evidence" = "gray40"),
                     labels = c("Sex info. in GEO" = "in GEO", "Sex info. in paper" = "in paper", "No evidence" = "No evidence")) +
  scale_x_discrete(labels = setNames(sus_n$label, sus_n$Sex)) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)), size = "none") +
  labs(x = "Sex (# of GSMs)", y = "\nChr.Y/Chr.X gene # ratio", color = "  Annotation\n  evidence") +
  theme_minimal(base_size = 16) +
  theme(legend.title = element_text(size = 14),
    legend.box.spacing = unit(0, "lines"),
    legend.margin = margin(0, 0, 0, 0),
    legend.position = "right"
  )


p_male <- read.csv("data/figure_data/2_ddqc_scrublet_CMA/AT_LOTKA_p_male_scsn.csv")

g3.1 <- ggplot() +
  geom_histogram(aes(log10(Y_X_ratio_feature_count + 1e-5)), plot_df |> filter(Sex == "Unknown")) +
  geom_line(aes(log10_YX, p_male * 200, color = scsn), p_male, linewidth = 1) +
  scale_x_continuous(breaks = -5:-2, labels = parse(text = paste0("10^", -5:-2))) +
  scale_y_continuous(name = "\nUnknown sex #", sec.axis = sec_axis(~ . / 200, name = "P(male)")) +
  coord_cartesian(xlim = c(-5, -1.3)) + theme_minimal(base_size = 16) +
  xlab(expression(log[10]*"(Y/X + "*10^-5*")")) +
  theme(legend.position = c(0, 1), legend.justification = c(0,1))


df_scsn <- read.csv("data/figure_data/2_ddqc_scrublet_CMA/AT_LOTKA_s2_2_1_malat1_neat1_mt_summary.csv")
plot_df_scsn <- df_scsn %>% select(GSM, scsn, Malat1_mean_norm_count, Neat1_mean_norm_count, Mean_mt_percent) %>%
  group_by(GSM, scsn) %>% pivot_longer(-1:-2, names_to = "Gene", values_to = "Value") %>%
  filter(!is.na(Value)) # 111 GSMs were removed in total as it did not contain the targeted genes

plot_df_scsn %>% group_by(Gene) %>% summarise(p = t.test(Value ~ scsn)$p.value)
# Gene                           p
# <chr>                      <dbl>
# 1 Malat1_mean_norm_count 4.60e-132
# 2 Mean_mt_percent        6.53e- 86
# 3 Neat1_mean_norm_count  7.21e-  7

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
g3.1 <- g3.1 + labs(tag = "e") + tag_theme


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
g1_bar <- ggplot(df_ct, aes(reorder(assigned_CL_ID, -n_cells), n_cells, fill = class_label)) +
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
g2_circle <- ggplot(df_cl) +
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
  labs(x = "Celltype", y = "Median nUMI per     \nGSM (log scale)")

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
  labs(x = paste0(N, " GSMs ordered by ranked cell #"), y = "Proportion", fill = "Celltype") + 
  theme(legend.position = "right", legend.justification = "top", legend.margin = margin(t = -60))
g_count <- ggplot(sample_order, aes(sample, n_cells_main, group = 1)) +
  geom_line(linewidth = 0.75) +
  scale_y_log10(breaks = c(1000,30000), labels = c("1K", "30K")) +
  theme_minimal(base_size = 16) + theme(axis.text.x = element_blank(), axis.title.x = element_blank(), panel.grid = element_blank()) +
  labs(y = "Cell #")

g0 <- ((g_prop + labs(tag = "i") + tag_theme) | ((g_count / g_bar) + plot_layout(heights = c(1,1.75))))


p1 <- wrap_elements(full = (g1 | g4 | g5 | g6) + plot_layout(widths = c(2,1,1,1))) /
  ((g2 | g3 | wrap_elements(full = g3.1)) + plot_layout(widths = c(1.3, 0.7, 1.75))) + plot_layout(heights = c(1,0.6))

p2 <- (((wrap_elements(full = g2_circle + labs(tag = "f") + tag_theme) | 
           (g1_bar + labs(tag = "g") + tag_theme)) + plot_layout(widths = c(1, 3))) /
         ((wrap_elements(full = g_umi + labs(tag = "h") + tag_theme) | 
             wrap_elements(full = g0)) + 
            plot_layout(widths = c(1, 2.5))))  +
  plot_layout(heights = c(1,1.3)) +
  theme(plot.tag = element_text(face = 'bold', size = 20))

p <- (wrap_elements(full = p1) / wrap_elements(full = p2)) + plot_layout(heights = c(6, 7))

ggsave("figure/2_ddqc_scrublet_CMA/3_sex_scsn_CMA_result.png", p, width = 11, height = 12)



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



