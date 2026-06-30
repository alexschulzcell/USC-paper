# =========================================================
# Final R2 analysis: epithelial-subset pseudotime check
#
# Purpose: test whether the original Slingshot trajectory is driven by
# off-trajectory non-epithelial clusters rather than differentiation-related
# structure.
#
# Removed clusters:
#     - Cluster 5  : contractile smooth-muscle-like (CNN1/LMOD1/TAGLN/ACTA2)
#     - Cluster 10 : Myofibroblast / mesenchymal-stromal (ACTA2/TAGLN/CNN1/COL1A1/A2/LUM/CDH2)
#     - Cluster 12 : neuronal-like (SNAP25/CNTN6/GALNT13)
# Kept intentionally: epithelial uUSC clusters, chondrogenic endpoint clusters,
# and the CDH1+ candidate intermediate cluster.
# =========================================================

source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))
source(file.path("scRNA-Seq", "revision", "00_revision_style_and_utils.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(slingshot)
  library(SingleCellExperiment)
  library(ggplot2)
  library(dplyr)
  library(viridis)
})

set.seed(1234)

in_obj   <- output_path("pseudotime", "integrated_USC_revision_pseudotime.rds")
out_dir  <- output_path("round2")
ckpt_dir <- output_path("round2_objects")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(ckpt_dir, recursive = TRUE, showWarnings = FALSE)

exclude_clusters <- c("5", "10", "12")

theme_pub <- function(base_size = 13) {
  theme_bw(base_size = base_size) +
    theme(panel.grid = element_blank(),
          plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5),
          axis.title = element_text(face = "bold"),
          legend.title = element_text(face = "bold"),
          legend.key = element_blank())
}
save_pub <- function(p, file, width = 7, height = 5) {
  ggsave(file.path(out_dir, file), plot = p, width = width, height = height,
         units = "in", device = cairo_pdf)
}

# ---------------------------------------------------------
# 1. Load + record OLD pseudotime (full object)
# ---------------------------------------------------------
usc_full <- readRDS(in_obj)
DefaultAssay(usc_full) <- "RNA"
Idents(usc_full) <- usc_full$seurat_clusters

old_pt <- data.frame(cell = colnames(usc_full),
                     seurat_clusters = as.character(usc_full$seurat_clusters),
                     stage = usc_full$stage,
                     pseudotime_old = usc_full$pseudotime,
                     stringsAsFactors = FALSE)

# ---------------------------------------------------------
# 2. Subset: remove non-epithelial off-trajectory clusters
# ---------------------------------------------------------
keep <- !(as.character(usc_full$seurat_clusters) %in% exclude_clusters)
cat("Removing clusters", paste(exclude_clusters, collapse = ","),
    "->", sum(!keep), "cells removed,", sum(keep), "retained\n")

usc <- subset(usc_full, cells = colnames(usc_full)[keep])
usc$seurat_clusters <- droplevels(factor(usc$seurat_clusters))
Idents(usc) <- usc$seurat_clusters

# ---------------------------------------------------------
# 3. Root selection (identical logic to template 07_):
#    uUSC-dominant cluster, highest median TOP2A then CytoTRACE2
# ---------------------------------------------------------
usc[["RNA"]] <- JoinLayers(usc[["RNA"]])
meta <- usc@meta.data
meta$cluster <- usc$seurat_clusters
meta$TOP2A <- FetchData(usc, vars = "TOP2A")$TOP2A

root_table <- meta %>%
  dplyr::filter(stage == "Undifferentiated USC") %>%
  dplyr::group_by(cluster) %>%
  dplyr::summarise(n_uusc = dplyr::n(),
                   median_CytoTRACE2 = median(CytoTRACE2_Score, na.rm = TRUE),
                   median_TOP2A = median(TOP2A, na.rm = TRUE),
                   median_PEC = median(PEC_score1, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::arrange(desc(median_TOP2A), desc(median_CytoTRACE2), desc(n_uusc))

write.csv(root_table, file.path(out_dir, "root_cluster_candidate_table_epithelial.csv"),
          row.names = FALSE)
root_cluster <- as.character(root_table$cluster[1])
cat("Selected root cluster:", root_cluster, "\n")

# ---------------------------------------------------------
# 4. Slingshot on existing UMAP embedding (subset of cells)
# ---------------------------------------------------------
usc_slim <- DietSeurat(usc, assays = "RNA", dimreducs = "umap", graphs = NULL, misc = FALSE)
DefaultAssay(usc_slim) <- "RNA"

sce <- as.SingleCellExperiment(usc_slim, assay = "RNA")
reducedDims(sce)$UMAP <- Embeddings(usc, "umap")
colData(sce)$seurat_clusters <- usc$seurat_clusters
colData(sce)$stage <- usc$stage

sce <- slingshot(sce, clusterLabels = "seurat_clusters", reducedDim = "UMAP",
                 start.clus = root_cluster, omega = TRUE)

pt_mat <- slingPseudotime(sce)
pseudotime <- if (is.null(dim(pt_mat))) pt_mat else rowMeans(pt_mat, na.rm = TRUE)
usc$pseudotime <- pseudotime[colnames(usc)]

n_lineages <- if (is.null(dim(pt_mat))) 1L else ncol(pt_mat)
cat("Number of lineages (new):", n_lineages, "\n")

# ---------------------------------------------------------
# 5. Summaries
# ---------------------------------------------------------
pt_summary <- usc@meta.data %>%
  dplyr::mutate(cluster = usc$seurat_clusters) %>%
  dplyr::group_by(stage, cluster) %>%
  dplyr::summarise(n = dplyr::n(),
                   median_pseudotime = median(pseudotime, na.rm = TRUE),
                   mean_pseudotime = mean(pseudotime, na.rm = TRUE),
                   .groups = "drop")
write.csv(pt_summary, file.path(out_dir, "pseudotime_summary_epithelial_by_stage_cluster.csv"),
          row.names = FALSE)

# ---------------------------------------------------------
# 6. Comparison OLD vs NEW (only on retained cells)
# ---------------------------------------------------------
cmp <- old_pt %>%
  dplyr::filter(cell %in% colnames(usc)) %>%
  dplyr::mutate(pseudotime_new = usc$pseudotime[cell])

sp <- suppressWarnings(cor(cmp$pseudotime_old, cmp$pseudotime_new,
                           method = "spearman", use = "complete.obs"))
pe <- suppressWarnings(cor(cmp$pseudotime_old, cmp$pseudotime_new,
                           method = "pearson", use = "complete.obs"))
cat(sprintf("Old-vs-new pseudotime correlation (retained cells): Spearman=%.3f  Pearson=%.3f\n", sp, pe))

# cluster-level ordering old vs new
clus_cmp <- cmp %>%
  dplyr::group_by(seurat_clusters) %>%
  dplyr::summarise(n = dplyr::n(),
                   median_old = median(pseudotime_old, na.rm = TRUE),
                   median_new = median(pseudotime_new, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::mutate(rank_old = rank(median_old), rank_new = rank(median_new)) %>%
  dplyr::arrange(median_new)
write.csv(clus_cmp, file.path(out_dir, "pseudotime_old_vs_new_by_cluster.csv"), row.names = FALSE)

rank_sp <- suppressWarnings(cor(clus_cmp$median_old, clus_cmp$median_new, method = "spearman"))

writeLines(c(
  "Pseudotime reanalysis without non-epithelial clusters (5,10,12) - comparison",
  sprintf("Zellen gesamt (alt): %d", nrow(old_pt)),
  sprintf("Zellen entfernt: %d", sum(!keep)),
  sprintf("Zellen behalten (neu): %d", sum(keep)),
  sprintf("Root-Cluster (neu): %s", root_cluster),
  sprintf("Anzahl Lineages (neu): %d", n_lineages),
  sprintf("Korrelation alt vs. neu (Zellebene): Spearman=%.3f, Pearson=%.3f", sp, pe),
  sprintf("Korrelation Cluster-Median-Reihenfolge alt vs. neu: Spearman=%.3f", rank_sp)
), file.path(out_dir, "pseudotime_comparison_summary.txt"))

# ---------------------------------------------------------
# 7. Figures
# ---------------------------------------------------------
curve_list <- slingCurves(sce)
curve_df <- bind_rows(lapply(seq_along(curve_list), function(i) {
  df <- as.data.frame(curve_list[[i]]$s[curve_list[[i]]$ord, ])
  colnames(df) <- c("UMAP_1", "UMAP_2"); df$Lineage <- paste0("Lineage_", i); df
}))

umap_df <- as.data.frame(Embeddings(usc, "umap"))
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
umap_df$pseudotime <- usc$pseudotime
umap_df$stage <- usc$stage
umap_df$cluster <- usc$seurat_clusters

p_pt <- ggplot(umap_df, aes(UMAP_1, UMAP_2, color = pseudotime)) +
  geom_point(size = 0.7) +
  geom_path(data = curve_df, aes(UMAP_1, UMAP_2, group = Lineage),
            inherit.aes = FALSE, colour = "black", linewidth = 0.8) +
  scale_color_viridis_c(option = "plasma", na.value = "grey80") +
  labs(title = "Pseudotime on epithelial subset (non-epithelial clusters 5/10/12 removed)",
       subtitle = paste("Root cluster:", root_cluster, "| lineages:", n_lineages),
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub()
save_pub(p_pt, "Fig_pseudotime_epithelial_subset.pdf", width = 7, height = 5)

p_stage <- VlnPlot(usc, features = "pseudotime", group.by = "stage", pt.size = 0) +
  labs(title = "Pseudotime by USC state (epithelial subset)", x = NULL, y = "Pseudotime") +
  theme_pub() + NoLegend()
save_pub(p_stage, "Fig_pseudotime_epithelial_by_stage.pdf", width = 6, height = 5)

p_cluster <- VlnPlot(usc, features = "pseudotime", group.by = "seurat_clusters", pt.size = 0) +
  labs(title = "Pseudotime across clusters (epithelial subset)",
       x = "Integrated cluster", y = "Pseudotime") +
  theme_pub() + NoLegend()
save_pub(p_cluster, "Fig_pseudotime_epithelial_by_cluster.pdf", width = 8, height = 5)

# old vs new scatter
p_cmp <- ggplot(cmp, aes(pseudotime_old, pseudotime_new)) +
  geom_point(size = 0.4, alpha = 0.3, colour = "grey30") +
  geom_abline(slope = 1, intercept = 0, colour = "red", linetype = "dashed") +
  labs(title = "Pseudotime: original (all clusters) vs. epithelial subset",
       subtitle = sprintf("retained cells; Spearman = %.3f", sp),
       x = "Pseudotime (original)", y = "Pseudotime (epithelial subset)") +
  theme_pub()
save_pub(p_cmp, "Fig_pseudotime_old_vs_new_scatter.pdf", width = 6, height = 5)

saveRDS(usc, file.path(ckpt_dir, "integrated_USC_epithelial_pseudotime.rds"))
cat("DONE. Outputs in", out_dir, "\n")
