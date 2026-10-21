library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyverse)
library(ggrepel)
library(tidygraph)
library(ggraph)
library(data.table)


setwd("~/Projects/Brain_Blast")
source("code/function/figure_function.R")
sub.project <- "1_dataset_curation"


df <- read.csv(paste0("data/figure_data/", sub.project, "/6_filter_process_261003.csv"))
df$Note[df$Note == "LLM"] <- "Failed LLM screening"
df$Note[df$Note == "Count"] <- "count data"
g1 <- SankeyArrow2(df, trans_log = TRUE, force = TRUE)


node_edge_df <- read.csv(paste0("data/figure_data/", sub.project, "/6_node_edge_target_UBERON_df_261005.csv"))
node_edge_df$Color <- c("lightblue", "orange")[match(node_edge_df$Mesoregion, c("Hippocampus", "Cortex"))]

node_edge_df <- node_edge_df %>% mutate(logCount = log10(Count)) 
g_tbl <- tbl_graph(nodes = node_edge_df %>% dplyr::select(ID, Label, Count, logCount),
                   edges = node_edge_df %>% dplyr::select(from, to), directed = TRUE)

str_first_upper <- function(x) str_c(str_to_upper(str_sub(x, 1, 1)), str_sub(x, 2))

g2 <- ggraph(g_tbl) +
  geom_edge_fan(aes(), strength = 0.5, edge_width = 0.25, alpha = 0.8) +
  geom_node_point(aes(size = logCount, fill = node_edge_df$Color),color = "gray30",shape = 21) +
  scale_fill_identity(name = "Region",breaks = c("orange", "lightblue"),
                      labels = c("Cortex", "Hippocampus   "), 
                      guide = guide_legend(override.aes = list(size = 3))) +
  scale_size_continuous(name = "GSM # (log scale)      ",breaks = log10(c(1, 8, 40, 200, 1000)),
                        labels = c(1, 8, 40, 200, 1000),limits = c(0, log10(1000))) +
  geom_node_text(aes(label = str_first_upper(Label)),repel = TRUE,size = 3) +
  theme_void() + theme(legend.position = "top", legend.box = "vertical",
                       plot.margin = margin(10, 10, 10, 10))



df <- read.csv(paste0("data/processed_data/", sub.project, "/6_2_10X_CH_WA_mouse_261003.csv"))
df$Model <- factor(df$Model, c("WT", "AD"))
df$Sex[df$GSM %in% c("GSM000003", "GSM000004")] <- "Mix" # as it's mixed
df$Age[df$GSM %in% c("GSM000003", "GSM000004")] <- "Unknown" # as it's mixed
df$Generalized_genotype_std[df$Generalized_genotype_std == "Other"] <- "NPM" # non-phenotypic mutant


df_region <- df %>% group_by(Model, GSM) %>% summarise(Mesoregion = unique(Mesoregion)) %>% 
  group_by(Model, Mesoregion) %>% summarise(Count = length(GSM))
g3 <- ggplot(df_region, aes(Mesoregion, Count, fill = Model)) + 
  geom_bar(stat = "identity", position = position_dodge2(preserve = "single")) +
  geom_text(aes(y = Count + 60, label = Count), position = position_dodge(width = 0.9)) +
  theme_minimal(base_size = 16) + labs(x = "Region", y = "GSM #") + 
  scale_fill_manual(values = c("#00bfc4", "#f8766d")) +
  scale_x_discrete(labels = c("CTX", "Both", "HIP")) +
  theme(legend.position = c(0.5, 1), legend.justification = c(0.65,1))


df_sex_age <- df %>% filter(Age != "Unknown") %>% 
  group_by(Model, GSM) %>% summarise(Sex = unique(Sex), Age = unique(as.numeric(Age)))
df_sex_age$Model <- paste0(ifelse(df_sex_age$Model == "WT", "b_", "a_"), df_sex_age$Model)
df_sex_age_summ <- df %>% mutate(Cat = ifelse(Age != "Unknown", "num", "unk")) %>%
  group_by(GSM, Model, Sex, Cat) %>% summarise(Age = unique(Age)) %>%
  group_by(Model, Sex) %>% summarise(n = paste0(sum(Cat == "num"), " (+", sum(Cat == "unk"),
                                                ifelse(unique(Sex) == "Female" & unique(Model) == "WT", " Unk.)", ")")),
                                     Age = 115)

df_sex_age$Sex <- paste0(ifelse(df_sex_age$Sex == "Unknown", "a_", ifelse(df_sex_age$Sex == "Mix", "b_", ifelse(df_sex_age$Sex == "Male", "c_", "d_"))), df_sex_age$Sex)
df_sex_age_summ$Sex <- paste0(ifelse(df_sex_age_summ$Sex == "Unknown", "a_", ifelse(df_sex_age_summ$Sex == "Mix", "b_", ifelse(df_sex_age_summ$Sex == "Male", "c_", "d_"))), df_sex_age_summ$Sex)
set.seed(42)
g4 <- ggplot(df_sex_age) + 
  geom_split_violin(aes(Sex, Age, fill = Model), alpha = 0.5, scale = "width") + 
  geom_jitter(aes(Sex, Age, fill = Model), position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75), size = 0.1) +
  geom_text(aes(Sex, Age, label = n), df_sex_age_summ[df_sex_age_summ$Model == "AD",], nudge_x = -0.2, hjust = 0) +
  geom_text(aes(Sex, Age, label = n), df_sex_age_summ[df_sex_age_summ$Model == "WT",], nudge_x = 0.2, hjust = 0) +
  theme_minimal(base_size = 16) + 
  scale_fill_manual(breaks = c("b_WT", "a_AD"), values = c("#00bfc4", "#f8766d"), labels = c("WT", "AD")) +
  scale_y_continuous(limits = c(-3, 180), name = "Age (weeks)              ", breaks = seq(0, 100, 20), 
                     expand = expansion(mult = c(0.1, 0))) +
  scale_x_discrete(labels = c("Unknown", "Mix", "Male", "Female")) + coord_flip() +
  theme(panel.grid.minor = element_blank())



df_treat <- df %>% group_by(Model, GSM) %>% summarise(Treatment = unique(Treatment_std)) %>% 
  group_by(Model, Treatment) %>% summarise(Count = length(GSM))
df_treat_ord <- df_treat %>% filter(Model == "WT") %>% group_by(Treatment) %>% summarise(n = sum(Count))
df_treat_ord <- df_treat_ord[order(-df_treat_ord$n), ]
df_treat$Treatment <- factor(df_treat$Treatment, c(df_treat_ord$Treatment, "Tau"))

df_treat2 <- df_treat |> ungroup() |> complete(Treatment, Model, fill = list(Count = 1)) |>
  mutate(dummy = !paste(Treatment, Model) %in% paste(df_treat$Treatment, df_treat$Model), label = ifelse(dummy, "", Count))

g5 <- ggplot(df_treat2, aes(reorder(gsub("_", " ", Treatment), -Count), Count, fill = Model, alpha = !dummy)) +
  geom_bar(stat = "identity", width = 0.75, position = position_dodge(width = 0.8)) +
  geom_text(aes(y = Count * 1.8, label = label), position = position_dodge(width = 0.9)) +
  theme_minimal(base_size = 16) + labs(x = "Treatment type", y = "GSM # (log scale)") +
  scale_fill_manual(values = c("#00bfc4", "#f8766d")) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0), guide = "none") +
  scale_y_continuous(trans = "log10", expand = expansion(mult = c(0, 0.1))) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  theme(legend.position = c(0.975,1), legend.justification = c(1,1))



df_gen_WT <- df %>% filter(Model == "WT") %>% group_by(Model, GSM) %>% summarise(Genotype = unique(Generalized_genotype_std)) %>% 
  group_by(Model, Genotype) %>% summarise(Count = length(GSM))

g6 <- ggplot(df_gen_WT, aes(reorder(gsub("_", " ", Genotype), -Count), Count)) +
  geom_bar(stat = "identity", width = 0.75) + scale_y_continuous(trans = "log10") +
  geom_text(aes(y = Count * 1.8, label = Count)) +
  theme_minimal(base_size = 16) + labs(x = "Genotype of WT model", y = "GSM # (log scale)") +
  scale_y_continuous(trans = "log10", expand = expansion(mult = c(0, 0.1))) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  theme(legend.position = c(0.975,1), legend.justification = c(1,1))


ad_group <- tribble(
  ~Generalized_genotype_std,       ~AD_group,
  
  "5xFAD",                         "Amyloid",
  "APP",                           "Amyloid",
  "APP;PS1",                       "Amyloid",
  "APP;PS1_KI",                    "Amyloid",
  "APP;PS1dE9",                    "Amyloid",
  "APP23",                         "Amyloid",
  "AppNL-G-F",                     "Amyloid",
  "APPPS1-21",                     "Amyloid",
  "J20",                           "Amyloid",
  "PS2;APP",                       "Amyloid",
  
  "MAPT_P301L",                    "Tau",
  "MAPT_P301S",                    "Tau",
  "PS19",                          "Tau",
  
  "3xTgAD",                        "Amyloid + Tau",
  "5xFAD;PS19",                    "Amyloid + Tau",
  "AppNL-G-F;MAPT_KI",             "Amyloid + Tau",
  "hTau;APPNL-G-F",                "Amyloid + Tau",
  "PS2;APP;MAPT_P301L",            "Amyloid + Tau",
  "TauPS2APP",                     "Amyloid + Tau",
  
  "APP;APOE3_KI",                  "Amyloid + risk\nmodifier",
  "APP;APOE4_KI",                  "Amyloid + risk\nmodifier",
  "J20;APOE4_KI",                  "Amyloid + risk\nmodifier",
  
  "MAPT_P301S;APOE3_KI",           "Tau + risk modifier",
  "MAPT_P301S;APOE4_KI",           "Tau + risk modifier",
  "MAPT_P301S;hTREM2_R47H_KI",     "Tau + risk modifier",
  "P301S;APOE4_KI",                "Tau + risk modifier",
  
  "APOE4_KI",                      "Risk-factor only",
  "hTREM2_R47H_KI",                "Risk-factor only",
  
  "WT",                            "Treatment-induced"
)

d_ad <- df |> filter(Model == "AD") |> count(Generalized_genotype_std, name = "n") |>
  left_join(ad_group, by = "Generalized_genotype_std") |>
  filter(!is.na(AD_group)) |> arrange(AD_group, desc(n)) |>
  mutate(y = rev(seq_len(n())), w = log10(n + 1))

d_group <- d_ad |> group_by(AD_group) |>
  summarise(n_group = sum(n), ymin = min(y), ymax = max(y), ymid = (ymin + ymax) / 2,
            n_genotype = n(),.groups = "drop") |>
  mutate(brace_size = 8 + n_genotype * 5, category_label = paste0(AD_group, "  (n = ", n_group, ")"))

make_arc <- function(x, y0, y1, width = 0.18, n = 100) {
  theta <- seq(-pi / 2, pi / 2, length.out = n)
  ym <- (y0 + y1) / 2; ry <- (y1 - y0) / 2
  tibble(x = x + width * cos(theta), y = ym + ry * sin(theta))
}
brace_df <- d_group |>
  mutate(brace = purrr::pmap(
    list(x = 1.75, y0 = ymin - 0.33, y1 = ymax + 0.33),
    ~ make_arc(..1, ..2, ..3, width = 0.16))) |> select(AD_group, brace) |> tidyr::unnest(brace)
g7 <- ggplot() +
  geom_rect(aes(xmin = -w * 0.5, xmax = 0, ymin = y - 0.33, ymax = y + 0.33), d_ad, 
            fill = rep(c("gray70", "gray20", "gray70", "gray20", "gray70", "gray20", "gray70"), c(10,6,2,2,3,4,1))) +
  geom_text(aes(x = -w * 0.5 - 0.06, y = y, label = n), d_ad, hjust = 1, size = 3.2) +
  geom_text(aes(x = -0.5, y = 31, label = "GSM # (log scale)"), size = 5) +
  geom_text(aes(x = 6.2, y = 31, label = "AD model category"), size = 5) +
  geom_segment(aes(x = 0, xend = 0, y = min(d_ad$y) - 0.5, yend = max(d_ad$y) + 0.5), linewidth = 0.5) +
  geom_text(aes(x = 0.08, y = y, label = Generalized_genotype_std), d_ad, hjust = 0, size = 3.5) +
  geom_path(aes(x = x + 2.8, y = y, group = AD_group), brace_df, linewidth = 0.5) +
  geom_text(aes(x = 5,y = ymid,label = paste0(AD_group, ifelse(AD_group == "Amyloid", " (n = ", " ("), n_group, ")")),
            d_group,hjust = 0, size = 4, lineheight = 0.75) +
  coord_cartesian(xlim = c(-max(d_ad$w) - 0.6, 4), clip = "off") +
  scale_x_continuous(breaks = NULL) +
  scale_y_continuous(breaks = NULL,expand = expansion(add = c(0.5, 1.5))) +
  labs(x = NULL, y = NULL) + theme_minimal(base_size = 16) +
  theme(panel.grid = element_blank(), plot.margin = margin(10, -50, 10, -40))


g1 <- g1 + labs(tag = "a") + tag_theme
g4 <- g4 + labs(tag = "b") + tag_theme
g3 <- g3 + labs(tag = "c") + tag_theme
g2 <- g2 + labs(tag = "d") + tag_theme
g5 <- g5 + labs(tag = "e") + tag_theme
g6 <- g6 + labs(tag = "f") + tag_theme
g7 <- g7 + labs(tag = "g") + tag_theme


p1 <- (wrap_elements(full = g1) | g4) + plot_layout(widths = c(1.5,1))

p2 <- ((g3 + ggtitle("Region") + theme(plot.title = element_text(size = 16, hjust = 0.5), axis.title.x = element_blank())) | 
         (g5 + ggtitle("Treatment type") + theme(plot.title = element_text(size = 16, hjust = 0.5), axis.title.x = element_blank())) | 
         (g6 + ggtitle("Genotype of WT model") + theme(plot.title = element_text(size = 16, hjust = 0.5), axis.title.x = element_blank()))) +
  plot_layout(widths = c(1,2.25,1.5))

p3 <- wrap_elements(full = g2) | wrap_elements(full = g7) + plot_layout(widths = c(1,1.25))

p <- (wrap_elements(full = p1) / p2 / p3) + plot_layout(heights = c(1.1,0.75,2))

ggsave("figure/1_data_curation/1_curation_annotation_results.png", p, width = 11, height = 11)
ggsave("figure/1_data_curation/1_curation_annotation_results.pdf", p, width = 11, height = 11)



df1 <- read.csv("data/figure_data/1_dataset_curation/AT_LOTKA_s1_2_8_prf_per_gen.csv")
df1$split <- ifelse(df1$split == "train", "Train", "Validation")
df1$metric <- ifelse(df1$metric == "precision", "Precision", ifelse(df1$metric == "recall", "Recall", "F1"))
g1 <- ggplot(df1, aes(generation, value, color = metric)) + 
  geom_line() +
  geom_point() + labs(y = "Score", x = "Prompt generation", color = "Metric") +
  facet_grid(~split) + theme_minimal(base_size = 16) + scale_y_continuous(limits = c(0.8, 1))
df2 <- read.csv("data/figure_data/1_dataset_curation/AT_LOTKA_s1_2_8_prf_gen3_test.csv")
df2$metric <- ifelse(df2$metric == "precision", "Pre.", ifelse(df2$metric == "recall", "Rec.", "F1"))
g2 <- ggplot(df2, aes(metric, value, fill = metric)) + labs(y = "Score @ gen. 3", x = "Metric") +
  geom_bar(stat = "identity") + theme_minimal(base_size = 16) + 
  coord_cartesian(ylim = c(0.8, 1)) + theme(legend.position = "")

p <- (g1 | g2) + plot_layout(widths = c(4,1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave("figure/1_data_curation/2_gemma_performance.png", p, width = 11, height = 3)
ggsave("figure/1_data_curation/2_gemma_performance.pdf", p, width = 11, height = 3)




CNS_df <- read.csv(paste0("data/figure_data/", sub.project, "/4_annotated_all_CNS_region.csv"))

sum(CNS_df$Count[CNS_df$Meso == "Cortex"]) # 2514
sum(CNS_df$Count[CNS_df$Meso == "Hippocampus"]) # 1879
sum(CNS_df$Count[CNS_df$Meso == "Other"]) # 1254
# Undetermined_ub # 67
# Peripheral_ub # 382
g1 <- ggplot(data.frame(y = c(2514,1879,1254,382,77), x = c("CTX","HIP","Other brain region","Peripheral","Undetermined")), aes(x,y)) +
  geom_bar(stat = "identity", fill = "gray92", color = "gray30") + theme_classic(base_size = 16) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), axis.title.x = element_blank()) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), name = "Frequency")

g2 <- ggplot(subset(CNS_df, Count > 10), aes(reorder(str_to_sentence(Name), Count), Count, fill = Meso)) + geom_bar(stat = "identity") + 
  coord_flip() + scale_fill_manual(values = c("orange", "lightblue", "gray90"), name = "Region") +
  scale_y_continuous(trans = "log10", expand = expansion(mult = c(0, 0.05))) + 
  theme_classic(base_size = 16) + labs(x = "UBERON term", y = "Frequency (log scale)") +
  theme(axis.text.y = element_text(size = 10), legend.position = "", 
        panel.grid.major.x = element_line(color = "gray90", linewidth = 0.25))
g3 <- ggplot(subset(CNS_df, Count <= 10), aes(reorder(str_to_sentence(Name), Count), Count, fill = Meso)) + geom_bar(stat = "identity") + 
  coord_flip() + scale_fill_manual(values = c("orange", "lightblue", "gray90"), name = "Region") +
  scale_y_continuous(breaks = seq(0,10,2), expand = expansion(mult = c(0, 0.05))) + 
  theme_classic(base_size = 16) + labs(x = "UBERON term", y = "Frequency") +
  theme(axis.text.y = element_text(size = 10), legend.position = c(0.7,0.1), legend.justification = c(0.5,0.5), 
        panel.grid.major.x = element_line(color = "gray90", linewidth = 0.25))

p <- ((wrap_elements(full = ((plot_spacer() | (g1 + labs(tag = "a                   ") + tag_theme)) + plot_layout(widths = c(1,5)))) / 
    (g2 + labs(tag = "b") + tag_theme)) + plot_layout(heights = c(2.5,4))) | g3

ggsave("figure/1_data_curation/3_all_annotated_regions.png", p, width = 11, height = 9)
ggsave("figure/1_data_curation/3_all_annotated_regions.pdf", p, width = 11, height = 9)



model_df <- read.csv(paste0("data/figure_data/", sub.project, "/4_annotated_CTX_HIP_model.csv"))
model_df <- model_df[order(-model_df$n), ]
model_df$Var1[model_df$Var1 == "Unknown"] <- "Undetermined"
g1 <- ggplot(model_df[1:34,], aes(reorder(Var1, n), n)) + geom_bar(stat = "identity", fill = "gray92", color = "gray30") + 
  coord_flip() + scale_y_continuous(trans = "log10", expand = expansion(mult = c(0, 0.05))) + 
  theme_classic(base_size = 16) + labs(x = "Experimental model", y = "Frequency (log scale)") +
  theme(axis.text.y = element_text(size = 10), panel.grid.major.x = element_line(color = "gray90", linewidth = 0.25))
g2 <- ggplot(model_df[-1:-34,], aes(reorder(Var1, n), n)) + geom_bar(stat = "identity", fill = "gray92", color = "gray30") + 
  coord_flip() + scale_y_continuous(expand = expansion(mult = c(0, 0.05))) + 
  theme_classic(base_size = 16) + labs(x = "Experimental model", y = "Frequency") +
  theme(axis.text.y = element_text(size = 10), panel.grid.major.x = element_line(color = "gray90", linewidth = 0.25))

p <- g1 | g2

ggsave("figure/1_data_curation/4_all_annotated_model.png", p, width = 11, height = 6)
ggsave("figure/1_data_curation/4_all_annotated_model.pdf", p, width = 11, height = 6)



treat_df <- read.csv(paste0("data/figure_data/", sub.project, "/4_annotated_treatment.csv"))
treat_df$Var1 <- gsub("_", " ", treat_df$Var1)
treat_df <- treat_df[order(-treat_df$Freq), ]
g1 <- ggplot(treat_df[1:28,], aes(reorder(Var1, Freq), Freq)) + geom_bar(stat = "identity", fill = "gray92", color = "gray30") + 
  coord_flip() + scale_y_continuous(trans = "log10", expand = expansion(mult = c(0, 0.05))) + 
  theme_classic(base_size = 16) + labs(x = "Experimental treatment", y = "Frequency (log scale)") +
  theme(axis.text.y = element_text(size = 10), panel.grid.major.x = element_line(color = "gray90", linewidth = 0.25))
g2 <- ggplot(treat_df[-1:-28,], aes(reorder(Var1, Freq), Freq)) + geom_bar(stat = "identity", fill = "gray92", color = "gray30") + 
  coord_flip() + scale_y_continuous(expand = expansion(mult = c(0, 0.05))) + 
  theme_classic(base_size = 16) + labs(x = "Experimental treatment", y = "Frequency") +
  theme(axis.text.y = element_text(size = 10), panel.grid.major.x = element_line(color = "gray90", linewidth = 0.25))

p <- g1 | g2

ggsave("figure/1_data_curation/5_all_annotated_treatment_non_WT_AD.png", p, width = 11, height = 5.6)
ggsave("figure/1_data_curation/5_all_annotated_treatment_non_WT_AD.pdf", p, width = 11, height = 5.6)


