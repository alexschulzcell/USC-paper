library(readxl)
library(dplyr)
library(tidyr)
library(writexl)
library(stringr)
library(purrr)


clean_qpcr_data <- function(file_path, sheet = 2, remove_pattern = "^KO|^chKO|^oKO") {
  read_excel(file_path, col_names = TRUE, sheet = sheet) %>%
    mutate(
      CT_raw = CT,
      undet = CT_raw == "Undetermined",
      
      # normalize strings
      CT = as.character(CT_raw),
      CT = if_else(str_detect(CT, "^\\d{5}$"),
                   str_replace(CT, "^(\\d+)(\\d{3})$", "\\1.\\2"),
                   CT),
      CT = str_replace(CT, ",", "."),
      
      # numeric version BEFORE forcing 40 for undetected (NA for undet)
      CT_num_pre40 = as.numeric(if_else(undet, NA_character_, CT)),
      
      # CT used for statistics: set NA or >=40 to 40
      CT_for_stats = if_else(is.na(CT_num_pre40) | CT_num_pre40 >= 40,
                             40,
                             CT_num_pre40)
    ) %>%
    filter(!str_detect(Sample, remove_pattern))
}

collapse_replicates <- function(data) {
  data %>%
    group_by(Sample, Target) %>%
    summarise(
      tech_n = n(),
      tech_nonNA = sum(!is.na(CT_num_pre40)),      
      tech_any_undet = any(undet, na.rm = TRUE),  
      mean_CT = ifelse(tech_nonNA > 0,
                       mean(CT_for_stats, na.rm = TRUE),  
                       40),
      sd_CT = ifelse(tech_nonNA > 1,
                     sd(CT_for_stats[!is.na(CT_num_pre40)], na.rm = TRUE),
                     NA_real_),
      .groups = "drop"
    ) %>%
    mutate(all_ND = tech_nonNA == 0)
}

compute_per_gene <- function(df_collapsed, target_gene, hk_gene, reference_pattern) {
  target_df <- df_collapsed %>%
    filter(Target == target_gene) %>%
    rename(mean_CT_gene = mean_CT,
           tech_n_gene = tech_n,
           tech_nonNA_gene = tech_nonNA,
           sd_CT_gene = sd_CT,
           gene_any_undet = tech_any_undet,
           gene_all_ND = all_ND) %>%
    select(Sample, mean_CT_gene, tech_n_gene, tech_nonNA_gene, sd_CT_gene, gene_any_undet, gene_all_ND)
  
  hk_df <- df_collapsed %>%
    filter(Target == hk_gene) %>%
    rename(mean_CT_hk = mean_CT,
           tech_n_hk = tech_n,
           tech_nonNA_hk = tech_nonNA,
           sd_CT_hk = sd_CT,
           hk_any_undet = tech_any_undet,
           hk_all_ND = all_ND) %>%
    select(Sample, mean_CT_hk, tech_n_hk, tech_nonNA_hk, sd_CT_hk, hk_any_undet, hk_all_ND)
  
  joined <- full_join(target_df, hk_df, by = "Sample") %>%
    mutate(
      Gene = target_gene,
      # flag TRUE if all replicates were undetected OR any replicate was originally 'Undetermined'
      Gene_ND = if_else(is.na(gene_all_ND), FALSE, gene_all_ND) | if_else(is.na(gene_any_undet), FALSE, gene_any_undet),
      HK_ND   = if_else(is.na(hk_all_ND), FALSE, hk_all_ND)       | if_else(is.na(hk_any_undet), FALSE, hk_any_undet),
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
      
      # explicit Prism-friendly columns:
      RQ_ND_flag = Any_ND,                              
      Mean_Normalized_RQ_for_Prism = if_else(Any_ND, NA_real_, Mean_Normalized_RQ)
    ) %>%
    select(Gene, Sample, mean_CT_gene, mean_CT_hk,
           tech_n_gene, tech_nonNA_gene, sd_CT_gene,
           tech_n_hk, tech_nonNA_hk, sd_CT_hk,
           Gene_ND, HK_ND, Any_ND, RQ_ND_flag,
           Delta_Ct, DeltaDelta_Ct, Normalized_RQ, Mean_Normalized_RQ, Mean_Normalized_RQ_for_Prism)
}

collapse_replicates <- function(data) {
  data %>%
    group_by(Sample, Target) %>%
    summarise(
      tech_n = n(),
      tech_nonNA = sum(!is.na(CT_num_pre40)),      
      tech_any_undet = any(undet, na.rm = TRUE),   
      mean_CT = ifelse(tech_nonNA > 0,
                       mean(CT_for_stats, na.rm = TRUE),  
                       40),
      sd_CT = ifelse(tech_nonNA > 1,
                     sd(CT_for_stats[!is.na(CT_num_pre40)], na.rm = TRUE),
                     NA_real_),
      .groups = "drop"
    ) %>%
    mutate(all_ND = tech_nonNA == 0)
}

compute_per_gene <- function(df_collapsed, target_gene, hk_gene, reference_pattern) {
  target_df <- df_collapsed %>%
    filter(Target == target_gene) %>%
    rename(mean_CT_gene = mean_CT,
           tech_n_gene = tech_n,
           tech_nonNA_gene = tech_nonNA,
           sd_CT_gene = sd_CT,
           gene_any_undet = tech_any_undet,
           gene_all_ND = all_ND) %>%
    select(Sample, mean_CT_gene, tech_n_gene, tech_nonNA_gene, sd_CT_gene, gene_any_undet, gene_all_ND)
  
  hk_df <- df_collapsed %>%
    filter(Target == hk_gene) %>%
    rename(mean_CT_hk = mean_CT,
           tech_n_hk = tech_n,
           tech_nonNA_hk = tech_nonNA,
           sd_CT_hk = sd_CT,
           hk_any_undet = tech_any_undet,
           hk_all_ND = all_ND) %>%
    select(Sample, mean_CT_hk, tech_n_hk, tech_nonNA_hk, sd_CT_hk, hk_any_undet, hk_all_ND)
  
  joined <- full_join(target_df, hk_df, by = "Sample") %>%
    mutate(
      Gene = target_gene,
      Gene_ND = (if_else(is.na(gene_all_ND), FALSE, gene_all_ND))
      | (if_else(is.na(gene_any_undet), FALSE, gene_any_undet))
      | (if_else(is.na(mean_CT_gene), FALSE, mean_CT_gene >= 40)),
      HK_ND   = (if_else(is.na(hk_all_ND), FALSE, hk_all_ND))
      | (if_else(is.na(hk_any_undet), FALSE, hk_any_undet))
      | (if_else(is.na(mean_CT_hk), FALSE, mean_CT_hk >= 40)),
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
      # Prism-friendly flags/values:
      RQ_ND_flag = Any_ND,                                            
      Mean_Normalized_RQ_for_Prism = if_else(Any_ND, NA_real_, Mean_Normalized_RQ)
    ) %>%
    select(Gene, Sample, mean_CT_gene, mean_CT_hk,
           tech_n_gene, tech_nonNA_gene, sd_CT_gene,
           tech_n_hk, tech_nonNA_hk, sd_CT_hk,
           Gene_ND, HK_ND, Any_ND, RQ_ND_flag,
           Delta_Ct, DeltaDelta_Ct, Normalized_RQ, Mean_Normalized_RQ, Mean_Normalized_RQ_for_Prism)
}

experiments <- list(
  list(
    file_path = "RNA Seq Validation osteos_QuantStudio 12K Flex_export.xlsx",
    sheet = 2,
    remove_pattern = "^KO|^oKO",
    hk_gene = "RPLP0",
    genes = c("SPP1"),
    reference_pattern = "^oWT"
  ),
  list(
    file_path = "chDiff Wdh Alex_QuantStudio 12K Flex_export.xlsx",
    sheet = 2,
    remove_pattern = "^KO|^chKO",
    hk_gene = "RPLP0",
    genes = c("COL10A1"),
    reference_pattern = "^chWT"
  ),
  list(
    file_path = "chDiff bona fide marker_QuantStudio 12K Flex_export.xlsx",
    sheet = 2,
    remove_pattern = "^KO|^chKO",
    hk_gene = "RPLP0",
    genes = c("SOX9"),
    reference_pattern = "^chWT"
  ),
  list(
    file_path = "Alex qPCR RNA Seq Validierung_QuantStudio 12K Flex_export.xlsx",
    sheet = 3,
    remove_pattern = "^KO|^chKO",
    hk_gene = "RPLP0",
    genes = c("TIMP3"),
    reference_pattern = "^chWT"
  )
)

all_sheets <- list()

for (exp in experiments) {
  data <- clean_qpcr_data(exp$file_path, exp$sheet, exp$remove_pattern)
  collapsed <- collapse_replicates(data)
  
  results_list <- map(exp$genes, ~ compute_per_gene(collapsed, .x, exp$hk_gene, exp$reference_pattern))
  names(results_list) <- exp$genes
  results_list <- compact(results_list)
  
  combined <- bind_rows(results_list)
  
  summary_df <- combined %>%
    mutate(
      Condition = ifelse(str_detect(Sample, exp$reference_pattern), "reference", "differentiated"),
      ND_flag   = Any_ND
    ) %>%
    group_by(Gene) %>%
    summarise(
      mean_RQ_ref  = mean(Normalized_RQ[Condition == "reference"], na.rm = TRUE),
      n_ref        = sum(!is.na(Normalized_RQ[Condition == "reference"])),
      mean_RQ_diff = mean(Normalized_RQ[Condition == "differentiated"], na.rm = TRUE),
      n_diff       = sum(!is.na(Normalized_RQ[Condition == "differentiated"])),
      ttest_p = {
        dd_ref  <- DeltaDelta_Ct[Condition == "reference"]
        dd_diff <- DeltaDelta_Ct[Condition == "differentiated"]
        if (sum(!is.na(dd_ref)) >= 2 && sum(!is.na(dd_diff)) >= 2) {
          t.test(dd_ref, dd_diff)$p.value
        } else NA_real_
      },
      ttest_stat = {
        dd_ref  <- DeltaDelta_Ct[Condition == "reference"]
        dd_diff <- DeltaDelta_Ct[Condition == "differentiated"]
        if (sum(!is.na(dd_ref)) >= 2 && sum(!is.na(dd_diff)) >= 2) {
          as.numeric(t.test(dd_ref, dd_diff)$statistic)
        } else NA_real_
      },
      pct_samples_with_any_ND_ref  = mean(ND_flag[Condition == "reference"], na.rm = TRUE),
      pct_samples_with_any_ND_diff = mean(ND_flag[Condition == "differentiated"], na.rm = TRUE),
      .groups = "drop"
    )

  exp_prefix <- paste0(gsub("[^A-Za-z0-9]", "_", tools::file_path_sans_ext(basename(exp$file_path))),
                       "_s", exp$sheet)

  all_sheets[[paste0(exp_prefix, "_combined")]] <- combined
  all_sheets[[paste0(exp_prefix, "_summary")]]  <- summary_df
  
  message("Processed: ", exp_prefix, "  (rows in combined: ", nrow(combined), ")")
}  

message("Sheet names to be written: ", paste(names(all_sheets), collapse = ", "))

write_xlsx(all_sheets,
           "all_experiments_qPCR.xlsx")

