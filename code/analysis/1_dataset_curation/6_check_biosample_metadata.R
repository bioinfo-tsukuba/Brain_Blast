# Packages
library(readr)
library(dplyr)
library(purrr)
library(stringr)
library(rvest)
library(xml2)
library(tidyr)
library(jsonlite)
library(tibble)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"
STEP <- 6


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

d <- read_csv("~/Projects/Brain_Blast/data/original_data/1_dataset_curation/3_annotated_results_250430.csv")
subd <- d[!grepl("UNANNOTATED", d$Note), c("GSE", "GSM", "Note", "Age", "Sex")]
# subd <- d[!grepl("UNANNOTATED", d$Note) & d$Platform == "10X", c("GSE", "GSM", "Note", "Age", "Sex")]
subd <- subset(d, !grepl("UNANNOTATED", Note) & Platform == "10X")
subd$sex_available_GSM <- !(grepl("Sex: Unknown", subd$Note) | grepl("Sex: unknown", subd$Note) | grepl("nknown", subd$Sex))
subd$age_available_GSM <- !(grepl("Age: Unknown", subd$Note) | grepl("Age: unknown", subd$Note) | grepl("nknown", subd$Age))

subdf <- subd

gsm_ids <- subdf$GSM

# 1) get SAMN(s) per GSM
samn_lists <- fetch_samn_for_gsm_vec(gsm_ids)

gsm_samn <- tibble(
  GSM  = gsm_ids,
  SAMN = samn_lists
) |>
  unnest_longer(SAMN) |> distinct()

# 2) fetch BioSample attributes; keep only exact-match sex/age
attrs <- fetch_attrs_for_samn_vec(gsm_samn$SAMN) |>
  distinct()

# 3) reshape to wide (sex/age columns)
attrs_wide <- attrs |>
  mutate(attr = factor(attr, levels = c("sex", "age"))) |>
  pivot_wider(names_from = attr, values_from = value, values_fn = \(x) x[1])

# 4) join back to subd (may be 1:N if GSM→multiple SAMN)
subd_out <- subdf |>
  left_join(gsm_samn, by = "GSM") |>
  left_join(attrs_wide,  by = c("SAMN" = "samn"))

setwd("~/Projects/Brain_Blast/data/metadata/1_dataset_curation")
write.csv(subd_out, "6_10X_metadata_match_table.csv", row.names = F)

subd_out <- read.csv("6_10X_metadata_match_table.csv")

gsm_sex <- subd_out$GSM[!subd_out$sex_available_GSM]
sam_sex <- subd_out$GSM[is.na(subd_out$sex)]

all_gsm <- nrow(subd_out)
gsm_list <- list(GSM = gsm_sex, BioSample = sam_sex)
ggVennDiagram(gsm_list) + coord_flip() + scale_fill_gradient(low = "white", high = "white") + 
  ggtitle(paste0("Total GSM #: ", all_gsm, "\n\n# of GSM with unlabeled sex")) + 
  theme(plot.title = element_text(hjust = 0.5), legend.position = "")


gsm_age <- subd_out$GSM[!subd_out$age_available_GSM]
sam_age <- subd_out$GSM[is.na(subd_out$age)]

all_gsm <- nrow(subd_out)
gsm_list <- list(GSM = gsm_age, BioSample = sam_age)
ggVennDiagram(gsm_list) + coord_flip() + scale_fill_gradient(low = "white", high = "white") + 
  ggtitle(paste0("Total GSM #: ", all_gsm, "\n\n# of GSM with unlabeled age")) + 
  theme(plot.title = element_text(hjust = 0.5), legend.position = "")


subd_out$sex_available_BioSample <- !is.na(subd_out$sex)
subd_out$age_available_BioSample <- !is.na(subd_out$age)

subd1 <- subd_out %>%
  count(Predicted = sex_available_GSM, Actual = sex_available_BioSample) %>%  # Aを予測, Bを真値
  mutate(Predicted = factor(Predicted, levels = c(TRUE, FALSE)),
         Actual = factor(Actual, levels = c(TRUE, FALSE)),
         Availability = "Sex")

subd2 <- subd_out %>%
  count(Predicted = age_available_GSM, Actual = age_available_BioSample) %>%  # Aを予測, Bを真値
  mutate(Predicted = factor(Predicted, levels = c(TRUE, FALSE)),
         Actual = factor(Actual, levels = c(TRUE, FALSE)),
         Availability = "Age")

subd <- rbind(subd1, subd2)

# プロット
ggplot(subd, aes(x = Actual, y = Predicted, fill = 2 * n / sum(n))) +
  geom_tile(color = "black") +
  geom_text(aes(label = n), size = 4) +
  scale_fill_gradient2(low = "lightblue", high = "orange", mid = "white", 
                       name = "% total", midpoint = 0.3,
                      labels = scales::label_percent(accuracy = 1)) +
  labs(title = "Availability",
       x = "BioSample",
       y = "GSM") +
  theme_minimal() + facet_grid(~Availability)


# save attributes name as json
# first, correct SAMN ID which i failed to fetch last time (due to probably internet connection error)
setwd("~/Projects/Brain_Blast/data/metadata/1_dataset_curation")
subd_out <- read.csv("6_10X_metadata_match_table.csv")


gsm_ids <- subd_out$GSM[is.na(subd_out$SAMN)]

# # 1) get SAMN(s) per GSM
# samn_lists <- fetch_samn_for_gsm_vec(gsm_ids)
# 
# gsm_samn <- tibble(
#   GSM  = gsm_ids,
#   SAMN = samn_lists
# ) |>
#   unnest_longer(SAMN) |> distinct()

# somehow doesn't work...
# GSM6893295 ~ GSM6893350	do not have SAMN IDs ...
# GSM7048562, GSM7048564, GSM7048563 and GSM7048565 do not have SAMN IDs as they are super series
gsm_samn <- data.frame(GSM = gsm_ids,
                       SAMN = c("SAMN20229155", rep(NA, 56), "SAMN32513191", NA, NA,
                                "SAMN39893829", "SAMN13739944", "SAMN29096908",
                                "SAMN33144389", NA, NA, "SAMN38239408", "SAMN42841193"))
gsm_samn <- as.tibble(gsm_samn)

# 2) fetch BioSample attributes; keep only exact-match sex/age
attrs <- fetch_attrs_for_samn_vec(gsm_samn$SAMN) |>
  distinct()

# 3) reshape to wide (sex/age columns)
attrs_wide <- attrs |>
  mutate(attr = factor(attr, levels = c("sex", "age"))) |>
  pivot_wider(names_from = attr, values_from = value, values_fn = \(x) x[1])

# only two biosamples have age information
# > attrs_wide 
# # A tibble: 2 × 2
# samn         age         
# <chr>        <chr>       
# 1 SAMN33144389 13 weeks old
# 2 SAMN38239408 8 weeks  

subd1 <- subset(subd_out, !is.na(SAMN))
subd2 <- subset(subd_out, is.na(SAMN))
subd2$SAMN <- gsm_samn$SAMN[match(subd2$GSM, gsm_samn$GSM)]
subd2$age[subd2$SAMN == "SAMN33144389"] <- "13 weeks old"
subd2$age[subd2$SAMN == "SAMN38239408"] <- "8 weeks"

subd_out <- rbind(subd1, subd2)

setwd("~/Projects/Brain_Blast/data/metadata/1_dataset_curation")
write.csv(subd_out, "6_10X_metadata_match_table_ver2.csv", row.names = F)

subd_out <- read.csv("6_10X_metadata_match_table_ver2.csv")

out.list <- list()
for (i in 1 : nrow(subd_out)) {
  if (i %% 50 == 0 | i == nrow(subd_out)) {
    print(i)
    
    # --- JSONファイルに保存（配列として一括保存） ---
    setwd("~/Projects/Brain_Blast/data/metadata/1_dataset_curation")
    out_path <- "6_biosample_attributes.json"
    write_json(out.list, out_path, pretty = TRUE, auto_unbox = TRUE)
    
  }
  GSM <- subd_out$GSM[i]
  SAMN <- subd_out$SAMN[i]
  age <- subd_out$age_available_GSM[i]
  sex <- subd_out$sex_available_GSM[i]
  
  list <- list(GSM = GSM, SAMN = SAMN, age_available_GSM = age, sex_available_GSM = sex)
  
  if (!is.na(SAMN)) {
    attrs <- get_biosample_attr_map(SAMN)
    if(!is.null(attrs)) {
      list <- c(list, attrs)
    }
  }
  
  out.list[[i]] <- list
  
  Sys.sleep(1)  # NCBI への礼儀的スロットリング
}



## this is after 7_age_sex_extraction_biosample_ver2.py

library(jsonlite)

# ファイルに保存してある場合
setwd("~/Projects/Brain_Blast/data/metadata/1_dataset_curation")
list <- fromJSON("7_GSM_BioSample_LLM_ver2.json", simplifyDataFrame = FALSE, simplifyVector = FALSE)

df <- do.call(rbind, lapply(list, function(x) {
  y <- x[c("GSM", "SAMN", "age_available_GSM", "sex_available_GSM",
      "age_available_BioSample", "age_key_BioSample", "age_value_BioSample",
      "sex_available_BioSample", "sex_key_BioSample", "sex_value_BioSample")]
  y[unlist(lapply(y, is.null))] <- "NA"
  unlist(y)
}))
df <- as.data.frame(df)

gsm_note_tested <- setdiff(subd_out$GSM, df$GSM)




