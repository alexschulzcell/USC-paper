
library(readxl)
library(dplyr)
library(tidyr)
library(writexl)
library(stringr)
library(purrr)
library(tools) 


file_path <- "HSvsFBSstemness_QuantStudio 12K Flex_export.xlsx"
out_path  <- "HS_vs_FBS_stemness_RQ_with_NDflags.xlsx"

raw <- read_excel(file_path, col_names = TRUE, sheet = 2) %>%
  mutate(
    CT_raw = as.character(CT),
    undet = CT_raw == "Undetermined",
    CT_str = str_replace(CT_raw, ",", "."),
    # set numeric CT to NA when Undetermined
    CT_num = as.numeric(if_else(undet, NA_character_, CT_str)),
    # CT used for statistics: anything NA or >=40 becomes 40
    CT_for_stats = if_else(is.na(CT_num) | CT_num >= 40, 40, CT_num)
  )

collapsed <- raw %>%
  group_by(Sample, Target) %>%
  summarise(
    tech_n = n(),
    tech_nonNA = sum(!is.na(CT_num)),            # how many measured (not Undetermined)
    tech_any_undet = any(undet, na.rm = TRUE),   # whether any raw rep was Undetermined
    mean_CT = ifelse(tech_nonNA > 0,
                     mean(CT_for_stats[!is.na(CT_num)], na.rm = TRUE),
                     40),                         # force 40 when no measured reps
    sd_CT = ifelse(tech_nonNA > 1,
                   sd(CT_for_stats[!is.na(CT_num)], na.rm = TRUE),
                   NA_real_),
    .groups = "drop"
  ) %>%
  mutate(all_ND = tech_nonNA == 0)

compute_per_gene <- function(df_collapsed, target_gene, hk_gene = "RPLP0", reference_pattern = "^FBS") {
  target_df <- df_collapsed %>%
    filter(Target == target_gene) %>%
    select(Sample, mean_CT_gene = mean_CT, tech_n_gene = tech_n, tech_nonNA_gene = tech_nonNA,
           sd_CT_gene = sd_CT, gene_any_undet = tech_any_undet, gene_all_ND = all_ND)
  
  hk_df <- df_collapsed %>%
    filter(Target == hk_gene) %>%
    select(Sample, mean_CT_hk = mean_CT, tech_n_hk = tech_n, tech_nonNA_hk = tech_nonNA,
           sd_CT_hk = sd_CT, hk_any_undet = tech_any_undet, hk_all_ND = all_ND)
  
  joined <- full_join(target_df, hk_df, by = "Sample") %>%
    mutate(
      Gene = target_gene,
      Gene_ND = (ifelse(is.na(gene_all_ND), FALSE, gene_all_ND))
      | (ifelse(is.na(gene_any_undet), FALSE, gene_any_undet))
      | (ifelse(is.na(mean_CT_gene), FALSE, mean_CT_gene >= 40)),
      HK_ND   = (ifelse(is.na(hk_all_ND), FALSE, hk_all_ND))
      | (ifelse(is.na(hk_any_undet), FALSE, hk_any_undet))
      | (ifelse(is.na(mean_CT_hk), FALSE, mean_CT_hk >= 40)),
      Any_ND  = Gene_ND | HK_ND,
      Delta_Ct = mean_CT_gene - mean_CT_hk
    )
  
  if (nrow(joined) == 0) return(NULL)
  

  ref_delta_mean <- joined %>%
    filter(str_detect(Sample, reference_pattern)) %>%
    summarise(m = mean(Delta_Ct, na.rm = TRUE)) %>%
    pull(m)
  
  joined <- joined %>%
    mutate(
      DeltaDelta_Ct = Delta_Ct - ref_delta_mean,
      Normalized_RQ_raw = 2^(-DeltaDelta_Ct)
    )
  
  ref_mean_rq <- joined %>%
    filter(str_detect(Sample, reference_pattern)) %>%
    summarise(m = mean(Normalized_RQ_raw, na.rm = TRUE)) %>%
    pull(m)
  
  joined %>%
    mutate(
      Normalized_RQ = Normalized_RQ_raw / ref_mean_rq,
      Mean_Normalized_RQ = Normalized_RQ,
      # Prism-friendly outputs
      RQ_ND_flag = Any_ND,
      Mean_Normalized_RQ_for_Prism = if_else(Any_ND, NA_real_, Mean_Normalized_RQ)
    ) %>%
    select(Gene, Sample, mean_CT_gene, mean_CT_hk,
           tech_n_gene, tech_nonNA_gene, sd_CT_gene,
           tech_n_hk, tech_nonNA_hk, sd_CT_hk,
           Gene_ND, HK_ND, Any_ND, RQ_ND_flag,
           Delta_Ct, DeltaDelta_Ct, Normalized_RQ, Mean_Normalized_RQ, Mean_Normalized_RQ_for_Prism)
}

genes <- sort(unique(collapsed$Target))
genes <- setdiff(genes, "RPLP0")

results_list <- map(genes, ~ compute_per_gene(collapsed, .x, hk_gene = "RPLP0", reference_pattern = "^FBS"))
names(results_list) <- genes
results_list <- compact(results_list)

combined <- bind_rows(results_list)

summary_df <- combined %>%
  mutate(
    SerumType = ifelse(str_detect(Sample, "^FBS"), "FBS", "HS"),
    ND_flag   = Any_ND
  ) %>%
  group_by(Gene) %>%
  summarise(
    mean_RQ_FBS = mean(Normalized_RQ[SerumType == "FBS"], na.rm = TRUE),
    n_FBS       = sum(!is.na(Normalized_RQ[SerumType == "FBS"])),
    mean_RQ_HS  = mean(Normalized_RQ[SerumType == "HS"], na.rm = TRUE),
    n_HS        = sum(!is.na(Normalized_RQ[SerumType == "HS"])),
    ttest_p = {
      dd_fbs <- DeltaDelta_Ct[SerumType == "FBS"]
      dd_hs  <- DeltaDelta_Ct[SerumType == "HS"]
      if (sum(!is.na(dd_fbs)) >= 2 && sum(!is.na(dd_hs)) >= 2) {
        t.test(dd_fbs, dd_hs)$p.value
      } else NA_real_
    },
    ttest_stat = {
      dd_fbs <- DeltaDelta_Ct[SerumType == "FBS"]
      dd_hs  <- DeltaDelta_Ct[SerumType == "HS"]
      if (sum(!is.na(dd_fbs)) >= 2 && sum(!is.na(dd_hs)) >= 2) {
        as.numeric(t.test(dd_fbs, dd_hs)$statistic)
      } else NA_real_
    },
    pct_samples_with_any_ND_FBS = mean(ND_flag[SerumType == "FBS"], na.rm = TRUE),
    pct_samples_with_any_ND_HS  = mean(ND_flag[SerumType == "HS"], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Gene)

sheets <- list()
for (g in names(results_list)) {
  sheet_name <- paste0(substr(g, 1, 25), "_RQ")
  sheets[[sheet_name]] <- results_list[[g]]
}
sheets[["combined"]] <- combined
sheets[["summary"]]  <- summary_df

write_xlsx(sheets, out_path)
message("Written Excel to: ", out_path)


file_path <- "AlexHsDiff_QuantStudio 12K Flex_export.xlsx"
out_path  <- "HS_vs_FBS_RQ_per_gene_collapsed_with_NDflags.xlsx"


raw <- read_excel(file_path, col_names = TRUE, sheet = 2) %>%
  mutate(
    CT_raw = as.character(CT),
    undet = CT_raw == "Undetermined",
    CT_str = str_replace(CT_raw, ",", "."),
    CT_num = as.numeric(if_else(undet, NA_character_, CT_str)),
    CT_for_stats = if_else(is.na(CT_num) | CT_num >= 40, 40, CT_num)
  )

collapsed <- raw %>%
  group_by(Sample, Target) %>%
  summarise(
    tech_n = n(),
    tech_nonNA = sum(!is.na(CT_num)),
    tech_any_undet = any(undet, na.rm = TRUE),
    mean_CT = ifelse(tech_nonNA > 0, mean(CT_for_stats[!is.na(CT_num)], na.rm = TRUE), 40),
    sd_CT = ifelse(tech_nonNA > 1, sd(CT_for_stats[!is.na(CT_num)], na.rm = TRUE), NA_real_),
    .groups = "drop"
  ) %>%
  mutate(all_ND = tech_nonNA == 0)

compute_per_gene <- function(df_collapsed, target_gene, hk_gene = "RPLP0", reference_pattern = "^ch") {
  target_df <- df_collapsed %>%
    filter(Target == target_gene) %>%
    select(Sample, mean_CT_gene = mean_CT, tech_n_gene = tech_n, tech_nonNA_gene = tech_nonNA,
           sd_CT_gene = sd_CT, gene_any_undet = tech_any_undet, gene_all_ND = all_ND)
  
  hk_df <- df_collapsed %>%
    filter(Target == hk_gene) %>%
    select(Sample, mean_CT_hk = mean_CT, tech_n_hk = tech_n, tech_nonNA_hk = tech_nonNA,
           sd_CT_hk = sd_CT, hk_any_undet = tech_any_undet, hk_all_ND = all_ND)
  
  joined <- full_join(target_df, hk_df, by = "Sample") %>%
    mutate(
      Gene = target_gene,
      Gene_ND = (ifelse(is.na(gene_all_ND), FALSE, gene_all_ND))
      | (ifelse(is.na(gene_any_undet), FALSE, gene_any_undet))
      | (ifelse(is.na(mean_CT_gene), FALSE, mean_CT_gene >= 40)),
      HK_ND   = (ifelse(is.na(hk_all_ND), FALSE, hk_all_ND))
      | (ifelse(is.na(hk_any_undet), FALSE, hk_any_undet))
      | (ifelse(is.na(mean_CT_hk), FALSE, mean_CT_hk >= 40)),
      Any_ND  = Gene_ND | HK_ND,
      Delta_Ct = mean_CT_gene - mean_CT_hk
    ) %>%
    select(Gene, Sample,
           mean_CT_gene, mean_CT_hk,
           tech_n_gene, tech_nonNA_gene, sd_CT_gene,
           tech_n_hk, tech_nonNA_hk, sd_CT_hk,
           Gene_ND, HK_ND, Any_ND, Delta_Ct)
  
  if (nrow(joined) == 0) return(NULL)
  
 
  ref_delta_mean <- joined %>%
    filter(str_detect(Sample, reference_pattern)) %>%
    summarise(m = mean(Delta_Ct, na.rm = TRUE)) %>%
    pull(m)
  
  joined <- joined %>%
    mutate(
      DeltaDelta_Ct = ifelse(is.na(Delta_Ct) | is.na(ref_delta_mean), NA_real_, Delta_Ct - ref_delta_mean),
      Normalized_RQ_raw = ifelse(is.na(DeltaDelta_Ct), NA_real_, 2^(-DeltaDelta_Ct))
    )
  
  ch_mean_rq <- joined %>%
    filter(str_detect(Sample, reference_pattern)) %>%
    summarise(m = mean(Normalized_RQ_raw, na.rm = TRUE)) %>%
    pull(m)
  
  joined <- joined %>%
    mutate(
      Normalized_RQ = ifelse(is.na(Normalized_RQ_raw) | is.na(ch_mean_rq), NA_real_, Normalized_RQ_raw / ch_mean_rq),
      Mean_Normalized_RQ = Normalized_RQ
    ) %>%
    select(Gene, Sample,
           mean_CT_gene, mean_CT_hk,
           tech_n_gene, tech_nonNA_gene, sd_CT_gene,
           tech_n_hk, tech_nonNA_hk, sd_CT_hk,
           Gene_ND, HK_ND, Any_ND,
           Delta_Ct, DeltaDelta_Ct, Normalized_RQ, Mean_Normalized_RQ)
  
  return(joined)
}

genes <- sort(unique(collapsed$Target))
genes <- setdiff(genes, "RPLP0")

results_list <- map(genes, ~ compute_per_gene(collapsed, .x, hk_gene = "RPLP0", reference_pattern = "^ch"))
names(results_list) <- genes
results_list <- compact(results_list)


combined <- bind_rows(results_list)


combined_summary <- combined %>%
  mutate(
    Condition = ifelse(str_detect(Sample, "^ch"), "chondrogenic", "undiff"),
    SerumType = ifelse(str_detect(Sample, "FBS"), "FBS", "HS"),
    ND_flag   = Any_ND
  ) %>%
  group_by(Gene, Condition) %>%
  summarise(
    mean_RQ_FBS = mean(Normalized_RQ[SerumType == "FBS"], na.rm = TRUE),
    n_FBS       = sum(!is.na(Normalized_RQ[SerumType == "FBS"])),
    mean_RQ_HS  = mean(Normalized_RQ[SerumType == "HS"], na.rm = TRUE),
    n_HS        = sum(!is.na(Normalized_RQ[SerumType == "HS"])),
    ttest_p = {
      dd_fbs <- DeltaDelta_Ct[SerumType == "FBS"]
      dd_hs  <- DeltaDelta_Ct[SerumType == "HS"]
      if (sum(!is.na(dd_fbs)) >= 2 && sum(!is.na(dd_hs)) >= 2) {
        t.test(dd_fbs, dd_hs)$p.value
      } else NA_real_
    },
    ttest_stat = {
      dd_fbs <- DeltaDelta_Ct[SerumType == "FBS"]
      dd_hs  <- DeltaDelta_Ct[SerumType == "HS"]
      if (sum(!is.na(dd_fbs)) >= 2 && sum(!is.na(dd_hs)) >= 2) {
        as.numeric(t.test(dd_fbs, dd_hs)$statistic)
      } else NA_real_
    },
    pct_samples_with_any_ND_FBS = mean(ND_flag[SerumType == "FBS"], na.rm = TRUE),
    pct_samples_with_any_ND_HS  = mean(ND_flag[SerumType == "HS"], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Gene, Condition)

sheets <- list()
for (g in names(results_list)) {
  sheet_name <- paste0(substr(g, 1, 25), "_RQ")
  sheets[[sheet_name]] <- results_list[[g]]
}
sheets[["combined"]] <- combined
sheets[["summary"]]  <- combined_summary

write_xlsx(sheets, out_path)
message("Written Excel to: ", out_path)
