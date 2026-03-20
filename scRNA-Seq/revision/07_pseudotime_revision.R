source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))
source(file.path("scRNA-Seq", "revision", "00_revision_style_and_utils.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(slingshot)
  library(SingleCellExperiment)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(viridis)
})

safe_dir_create("pseudotime")

usc <- readRDS(output_path("state_scores", "integrated_USC_revision_scored.rds"))

DefaultAssay(usc) <- "RNA"
Idents(usc) <- usc$seurat_clusters

meta <- usc@meta.data
meta$cluster <- usc$seurat_clusters

top2a_df <- FetchData(usc, vars = "TOP2A")
meta$TOP2A <- top2a_df$TOP2A

root_table <- meta %>%
  dplyr::filter(stage == "Undifferentiated USC") %>%
  dplyr::group_by(cluster) %>%
  dplyr::summarise(
    n_uusc = dplyr::n(),
    median_CytoTRACE2 = median(CytoTRACE2_Score, na.rm = TRUE),
    median_TOP2A = median(TOP2A, na.rm = TRUE),
    median_PEC = if ("PEC_score1" %in% colnames(meta)) median(PEC_score1, na.rm = TRUE) else NA_real_,
    .groups = "drop"
  ) %>%
  dplyr::arrange(desc(median_TOP2A), desc(median_CytoTRACE2), desc(n_uusc))

write.csv(root_table, output_path("pseudotime", "root_cluster_candidate_table.csv"), row.names = FALSE)

root_cluster <- as.character(root_table$cluster[1])
writeLines(root_cluster, output_path("pseudotime", "root_cluster_selected.txt"))

DefaultAssay(usc) <- "RNA"
usc[["RNA"]] <- JoinLayers(usc[["RNA"]])

usc_slim <- DietSeurat(
  usc,
  assays = "RNA",
  dimreducs = "umap",
  graphs = NULL,
  misc = FALSE
)

DefaultAssay(usc_slim) <- "RNA"

sce <- as.SingleCellExperiment(usc_slim, assay = "RNA")
reducedDims(sce)$UMAP <- Embeddings(usc, "umap")
colData(sce)$seurat_clusters <- usc$seurat_clusters
colData(sce)$stage <- usc$stage

sce <- slingshot(
  sce,
  clusterLabels = "seurat_clusters",
  reducedDim = "UMAP",
  start.clus = root_cluster,
  omega = TRUE
)

pt_mat <- slingPseudotime(sce)

if (is.null(dim(pt_mat))) {
  pseudotime <- pt_mat
} else {
  pseudotime <- rowMeans(pt_mat, na.rm = TRUE)
}

usc$pseudotime <- pseudotime[colnames(usc)]

pt_summary <- usc@meta.data %>%
  dplyr::mutate(cluster = usc$seurat_clusters) %>%
  dplyr::group_by(stage, cluster) %>%
  dplyr::summarise(
    n = dplyr::n(),
    median_pseudotime = median(pseudotime, na.rm = TRUE),
    mean_pseudotime = mean(pseudotime, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(pt_summary, output_path("pseudotime", "pseudotime_summary_by_stage_cluster.csv"), row.names = FALSE)

curve_list <- slingCurves(sce)

curve_df <- bind_rows(lapply(seq_along(curve_list), function(i) {
  df <- as.data.frame(curve_list[[i]]$s)
  colnames(df) <- c("UMAP_1", "UMAP_2")
  df$Lineage <- paste0("Lineage_", i)
  df
}))

umap_df <- as.data.frame(Embeddings(usc, "umap"))
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
umap_df$cell <- rownames(umap_df)
umap_df$pseudotime <- usc$pseudotime
umap_df$stage <- usc$stage
umap_df$cluster <- usc$seurat_clusters

p_pt <- ggplot(umap_df, aes(UMAP_1, UMAP_2, color = pseudotime)) +
  geom_point(size = 0.8) +
  geom_path(data = curve_df, aes(UMAP_1, UMAP_2, group = Lineage), inherit.aes = FALSE, colour = "black", linewidth = 0.8) +
  scale_color_viridis_c(option = "plasma", na.value = "grey80") +
  labs(
    title = "Pseudotime trajectory from undifferentiated to cartilage-like USC states",
    subtitle = paste("Root cluster selected from uUSC-dominant cells:", root_cluster),
    x = "UMAP 1",
    y = "UMAP 2"
  ) +
  theme_pub()

save_pub(p_pt, file.path("pseudotime", "Fig9_pseudotime_revision.pdf"), width = 7, height = 5)

p_stage <- VlnPlot(usc, features = "pseudotime", group.by = "stage", pt.size = 0) +
  labs(title = "Pseudotime progression by USC state", x = NULL, y = "Pseudotime") +
  theme_pub()

save_pub(p_stage, file.path("pseudotime", "Fig9b_pseudotime_by_stage.pdf"), width = 7, height = 5)

p_cluster <- VlnPlot(usc, features = "pseudotime", group.by = "seurat_clusters", pt.size = 0) +
  labs(title = "Pseudotime progression across integrated clusters", x = "Integrated cluster", y = "Pseudotime") +
  theme_pub()

save_pub(p_cluster, file.path("pseudotime", "Fig9c_pseudotime_by_cluster.pdf"), width = 8, height = 5)

p_stage_umap <- ggplot(umap_df, aes(UMAP_1, UMAP_2, color = stage)) +
  geom_point(size = 0.8, alpha = 0.8) +
  geom_path(data = curve_df, aes(UMAP_1, UMAP_2, group = Lineage), inherit.aes = FALSE, colour = "black", linewidth = 0.8) +
  labs(title = "Trajectory overlay on integrated USC states", x = "UMAP 1", y = "UMAP 2") +
  theme_pub()

save_pub(p_stage_umap, file.path("pseudotime", "Fig9d_trajectory_overlay_by_stage.pdf"), width = 7, height = 5)

saveRDS(usc, output_path("pseudotime", "integrated_USC_revision_pseudotime.rds"))
gc()