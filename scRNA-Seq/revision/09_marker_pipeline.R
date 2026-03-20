source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))
source(file.path("scRNA-Seq", "revision", "00_revision_style_and_utils.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
})

safe_dir_create("marker_checks")

usc <- readRDS(output_path("pseudotime", "integrated_USC_revision_pseudotime.rds"))

DefaultAssay(usc) <- "RNA"
Idents(usc) <- usc$seurat_clusters

meta <- usc@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  dplyr::mutate(
    cluster = as.character(seurat_clusters),
    stage_short = dplyr::recode(
      stage,
      "Undifferentiated USC" = "uUSCs",
      "Chondrogenically differentiated USC" = "chUSCs"
    )
  )

cluster_pt <- meta %>%
  dplyr::group_by(cluster) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    median_pseudotime = median(pseudotime, na.rm = TRUE),
    mean_pseudotime = mean(pseudotime, na.rm = TRUE),
    pseudotime_q25 = quantile(pseudotime, 0.25, na.rm = TRUE),
    pseudotime_q75 = quantile(pseudotime, 0.75, na.rm = TRUE),
    frac_uUSC = mean(stage_short == "uUSCs", na.rm = TRUE),
    frac_chUSC = mean(stage_short == "chUSCs", na.rm = TRUE),
    dominant_stage = ifelse(frac_chUSC >= 0.5, "chUSCs", "uUSCs"),
    .groups = "drop"
  ) %>%
  dplyr::arrange(median_pseudotime)

write.csv(cluster_pt, output_path("marker_checks", "cluster_pseudotime_summary.csv"), row.names = FALSE)

markers_all <- FindAllMarkers(
  usc,
  assay = "RNA",
  only.pos = TRUE,
  min.pct = 0.15,
  logfc.threshold = 0.25,
  return.thresh = 0.05
) %>%
  tibble::as_tibble() %>%
  dplyr::mutate(cluster = as.character(cluster)) %>%
  dplyr::arrange(cluster, desc(avg_log2FC), p_val_adj)

write.csv(markers_all, output_path("marker_checks", "integrated_cluster_markers_all.csv"), row.names = FALSE)

top10 <- markers_all %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE) %>%
  dplyr::ungroup()

top10_pt <- top10 %>%
  dplyr::left_join(cluster_pt, by = "cluster") %>%
  dplyr::select(
    cluster, n_cells, median_pseudotime, mean_pseudotime, pseudotime_q25, pseudotime_q75,
    dominant_stage, frac_uUSC, frac_chUSC, gene, avg_log2FC, pct.1, pct.2, p_val_adj
  ) %>%
  dplyr::arrange(median_pseudotime, desc(avg_log2FC))

write.csv(top10_pt, output_path("marker_checks", "integrated_cluster_markers_top10_with_pseudotime.csv"), row.names = FALSE)

pt_breaks <- quantile(cluster_pt$median_pseudotime, probs = c(0.33, 0.66), na.rm = TRUE)

cluster_pt <- cluster_pt %>%
  dplyr::mutate(
    pseudotime_bin = dplyr::case_when(
      median_pseudotime <= pt_breaks[[1]] ~ "early",
      median_pseudotime <= pt_breaks[[2]] ~ "mid",
      TRUE ~ "late"
    )
  )

top10_pt_bin <- top10 %>%
  dplyr::left_join(cluster_pt, by = "cluster") %>%
  dplyr::select(cluster, pseudotime_bin, median_pseudotime, dominant_stage, gene, avg_log2FC, pct.1, pct.2, p_val_adj) %>%
  dplyr::arrange(median_pseudotime, desc(avg_log2FC))

write.csv(top10_pt_bin, output_path("marker_checks", "integrated_cluster_markers_top10_with_pseudotime_bins.csv"), row.names = FALSE)

mid_clusters <- cluster_pt %>%
  dplyr::filter(median_pseudotime > pt_breaks[[1]], median_pseudotime <= pt_breaks[[2]]) %>%
  dplyr::pull(cluster)

mid_candidates <- top10_pt %>%
  dplyr::filter(cluster %in% mid_clusters) %>%
  dplyr::group_by(gene) %>%
  dplyr::summarise(
    n_mid_clusters = dplyr::n_distinct(cluster),
    best_log2FC = max(avg_log2FC, na.rm = TRUE),
    mean_pct1 = mean(pct.1, na.rm = TRUE),
    min_padj = min(p_val_adj, na.rm = TRUE),
    clusters = paste(sort(unique(cluster)), collapse = ", "),
    .groups = "drop"
  ) %>%
  dplyr::arrange(desc(n_mid_clusters), desc(best_log2FC), desc(mean_pct1))

write.csv(mid_candidates, output_path("marker_checks", "mid_pseudotime_marker_candidates.csv"), row.names = FALSE)