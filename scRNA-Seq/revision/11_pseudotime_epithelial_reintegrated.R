# =========================================================
# Final R2 analysis: strict epithelial-subset reintegration
#
# Purpose: repeat pseudotime after removing off-trajectory clusters and
# completely reprocessing the retained cells. This avoids relying on the old
# integrated embedding and is the strict robustness analysis described in the
# final manuscript.
#
# Removed clusters:
#   5  = contractile smooth-muscle-like (CNN1/LMOD1/TAGLN/ACTA2)
#   10 = Myofibroblast / mesenchymal-stromal
#   12 = neuronal-like (SNAP25/CNTN6/GALNT13)
# Kept intentionally: epithelial uUSC clusters, chondrogenic endpoint clusters,
# and the CDH1+ candidate intermediate cluster.
# =========================================================

source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))
source(file.path("scRNA-Seq", "revision", "00_revision_style_and_utils.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(future)
  library(slingshot)
  library(SingleCellExperiment)
  library(ggplot2)
  library(dplyr)
  library(viridis)
})

set.seed(1234)
plan("sequential")
options(future.globals.maxSize = 8 * 1024^3)

in_obj      <- output_path("pseudotime", "integrated_USC_revision_pseudotime.rds")
in_subset   <- output_path("round2_objects", "integrated_USC_epithelial_pseudotime.rds")
out_dir     <- output_path("round2")
ckpt_dir    <- output_path("round2_objects")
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
log_msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

# ---------------------------------------------------------
# 1. Load full integrated object, record original state
# ---------------------------------------------------------
log_msg("Loading full integrated object ...")
usc_full <- readRDS(in_obj)
DefaultAssay(usc_full) <- "RNA"
usc_full$orig_cluster   <- as.character(usc_full$seurat_clusters)
usc_full$pseudotime_orig <- usc_full$pseudotime

orig_meta <- data.frame(
  cell            = colnames(usc_full),
  orig_cluster    = usc_full$orig_cluster,
  stage           = usc_full$stage,
  pseudotime_orig = usc_full$pseudotime_orig,
  stringsAsFactors = FALSE
)

# ---------------------------------------------------------
# 2. Subset: drop off-trajectory non-epithelial clusters 5/10/12
# ---------------------------------------------------------
keep <- !(usc_full$orig_cluster %in% exclude_clusters)
log_msg(sprintf("Removing clusters %s -> %d removed, %d retained",
                paste(exclude_clusters, collapse = ","), sum(!keep), sum(keep)))

usc_sub <- subset(usc_full, cells = colnames(usc_full)[keep])
rm(usc_full); gc()

# keep per-cell scores needed later for root selection
carry_meta <- usc_sub@meta.data[, c("stage", "CytoTRACE2_Score", "PEC_score1",
                                     "orig_cluster", "pseudotime_orig")]

# ---------------------------------------------------------
# 3. Re-integration FROM SCRATCH (identical logic to script 05)
#    Split RNA assay back into the two samples by stage, re-normalise,
#    rPCA-integrate, re-cluster, re-UMAP.
# ---------------------------------------------------------
log_msg("Rebuilding per-sample objects from RNA counts ...")
DefaultAssay(usc_sub) <- "RNA"
usc_sub[["RNA"]] <- JoinLayers(usc_sub[["RNA"]])
counts <- LayerData(usc_sub, assay = "RNA", layer = "counts")

cells_u <- colnames(usc_sub)[usc_sub$stage == "Undifferentiated USC"]
cells_c <- colnames(usc_sub)[usc_sub$stage == "Chondrogenically differentiated USC"]
log_msg(sprintf("  uUSC cells: %d | chUSC cells: %d", length(cells_u), length(cells_c)))

uusc  <- CreateSeuratObject(counts = counts[, cells_u], project = "uUSC")
chusc <- CreateSeuratObject(counts = counts[, cells_c], project = "chUSC")
uusc$stage  <- "Undifferentiated USC"
chusc$stage <- "Chondrogenically differentiated USC"
rm(usc_sub, counts); gc()

obj_list <- list(uusc, chusc)
obj_list <- lapply(obj_list, function(x) {
  DefaultAssay(x) <- "RNA"
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
  x
})

log_msg("SelectIntegrationFeatures ...")
features <- SelectIntegrationFeatures(object.list = obj_list, nfeatures = 3000)

obj_list <- lapply(obj_list, function(x) {
  x <- ScaleData(x, features = features, verbose = FALSE)
  x <- RunPCA(x, features = features, verbose = FALSE)
  x
})

log_msg("FindIntegrationAnchors (rpca, dims 1:30) ...")
anchors <- FindIntegrationAnchors(object.list = obj_list,
                                  anchor.features = features,
                                  reduction = "rpca", dims = 1:30)
log_msg("IntegrateData ...")
usc <- IntegrateData(anchorset = anchors, dims = 1:30)
rm(obj_list, anchors, uusc, chusc); gc()

DefaultAssay(usc) <- "integrated"
usc <- ScaleData(usc, verbose = FALSE)
usc <- RunPCA(usc, verbose = FALSE)
usc <- FindNeighbors(usc, dims = 1:30, verbose = FALSE)
usc <- FindClusters(usc, resolution = 0.6, verbose = FALSE)
log_msg("RunUMAP ...")
usc <- RunUMAP(usc, dims = 1:30, verbose = FALSE)

# re-attach carried metadata (CytoTRACE2/PEC/orig_cluster/pseudotime_orig)
carry_meta <- carry_meta[colnames(usc), ]
usc$CytoTRACE2_Score <- carry_meta$CytoTRACE2_Score
usc$PEC_score1       <- carry_meta$PEC_score1
usc$stage            <- carry_meta$stage
usc$orig_cluster     <- carry_meta$orig_cluster
usc$pseudotime_orig  <- carry_meta$pseudotime_orig
usc$new_cluster      <- as.character(usc$seurat_clusters)

log_msg(sprintf("Re-integration done: %d cells, %d new clusters",
                ncol(usc), length(unique(usc$new_cluster))))

# ---------------------------------------------------------
# 4. Root selection (identical logic to template 07_):
#    uUSC-dominant cluster, highest median TOP2A then CytoTRACE2
# ---------------------------------------------------------
DefaultAssay(usc) <- "RNA"
usc[["RNA"]] <- JoinLayers(usc[["RNA"]])
Idents(usc) <- usc$seurat_clusters

meta <- usc@meta.data
meta$cluster <- usc$seurat_clusters
meta$TOP2A   <- FetchData(usc, vars = "TOP2A")$TOP2A

root_table <- meta %>%
  dplyr::filter(stage == "Undifferentiated USC") %>%
  dplyr::group_by(cluster) %>%
  dplyr::summarise(n_uusc = dplyr::n(),
                   median_CytoTRACE2 = median(CytoTRACE2_Score, na.rm = TRUE),
                   median_TOP2A = median(TOP2A, na.rm = TRUE),
                   median_PEC = median(PEC_score1, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::arrange(desc(median_TOP2A), desc(median_CytoTRACE2), desc(n_uusc))

write.csv(root_table, file.path(out_dir, "root_cluster_candidate_table_reintegrated.csv"),
          row.names = FALSE)
root_cluster <- as.character(root_table$cluster[1])
log_msg(sprintf("Selected root cluster (new numbering): %s", root_cluster))

# ---------------------------------------------------------
# 5. Slingshot on the NEW UMAP embedding
# ---------------------------------------------------------
usc_slim <- DietSeurat(usc, assays = "RNA", dimreducs = "umap", graphs = NULL, misc = FALSE)
DefaultAssay(usc_slim) <- "RNA"

sce <- as.SingleCellExperiment(usc_slim, assay = "RNA")
reducedDims(sce)$UMAP <- Embeddings(usc, "umap")
colData(sce)$seurat_clusters <- usc$seurat_clusters
colData(sce)$stage <- usc$stage

log_msg("Running Slingshot ...")
sce <- slingshot(sce, clusterLabels = "seurat_clusters", reducedDim = "UMAP",
                 start.clus = root_cluster, omega = TRUE)

pt_mat <- slingPseudotime(sce)
pseudotime <- if (is.null(dim(pt_mat))) pt_mat else rowMeans(pt_mat, na.rm = TRUE)
usc$pseudotime <- pseudotime[colnames(usc)]
n_lineages <- if (is.null(dim(pt_mat))) 1L else ncol(pt_mat)
log_msg(sprintf("Number of lineages (reintegrated): %d", n_lineages))

# ---------------------------------------------------------
# 6. Summaries
# ---------------------------------------------------------
pt_summary <- usc@meta.data %>%
  dplyr::mutate(cluster = usc$seurat_clusters) %>%
  dplyr::group_by(stage, cluster) %>%
  dplyr::summarise(n = dplyr::n(),
                   median_pseudotime = median(pseudotime, na.rm = TRUE),
                   mean_pseudotime = mean(pseudotime, na.rm = TRUE),
                   .groups = "drop")
write.csv(pt_summary, file.path(out_dir, "pseudotime_summary_reintegrated_by_stage_cluster.csv"),
          row.names = FALSE)

# Where do the original chondrogenic / Atlas-cartilage endpoint clusters (0/8/11)
# and the CDH1+ core (7) land in the new pseudotime?
endpoint_summary <- usc@meta.data %>%
  dplyr::group_by(orig_cluster) %>%
  dplyr::summarise(n = dplyr::n(),
                   stage_top = names(which.max(table(stage))),
                   median_pt_new = median(pseudotime, na.rm = TRUE),
                   median_pt_orig = median(pseudotime_orig, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::arrange(median_pt_new)
write.csv(endpoint_summary, file.path(out_dir, "pseudotime_reintegrated_by_orig_cluster.csv"),
          row.names = FALSE)

# ---------------------------------------------------------
# 7. Comparison (a): reintegrated vs ORIGINAL trajectory (cell level)
# ---------------------------------------------------------
cmp_orig <- orig_meta %>%
  dplyr::filter(cell %in% colnames(usc)) %>%
  dplyr::mutate(pseudotime_new = usc$pseudotime[cell])

sp_o <- suppressWarnings(cor(cmp_orig$pseudotime_orig, cmp_orig$pseudotime_new,
                             method = "spearman", use = "complete.obs"))
pe_o <- suppressWarnings(cor(cmp_orig$pseudotime_orig, cmp_orig$pseudotime_new,
                             method = "pearson", use = "complete.obs"))
log_msg(sprintf("vs ORIGINAL: Spearman=%.3f Pearson=%.3f", sp_o, pe_o))

# cluster-level ordering: original cluster median (orig PT) vs new PT
clus_cmp <- cmp_orig %>%
  dplyr::group_by(orig_cluster) %>%
  dplyr::summarise(n = dplyr::n(),
                   median_orig = median(pseudotime_orig, na.rm = TRUE),
                   median_new  = median(pseudotime_new,  na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::mutate(rank_orig = rank(median_orig), rank_new = rank(median_new)) %>%
  dplyr::arrange(median_new)
write.csv(clus_cmp, file.path(out_dir, "pseudotime_reintegrated_vs_orig_by_cluster.csv"),
          row.names = FALSE)
rank_sp_o <- suppressWarnings(cor(clus_cmp$median_orig, clus_cmp$median_new, method = "spearman"))

# ---------------------------------------------------------
# 8. Comparison (b): reintegrated vs subset-on-OLD-UMAP
# ---------------------------------------------------------
sp_s <- pe_s <- NA_real_
if (file.exists(in_subset)) {
  log_msg("Loading subset-on-old-UMAP object for comparison ...")
  sub <- readRDS(in_subset)
  sub_pt <- data.frame(cell = colnames(sub),
                       pseudotime_subset = sub$pseudotime,
                       stringsAsFactors = FALSE)
  rm(sub); gc()
  cmp_sub <- sub_pt %>%
    dplyr::filter(cell %in% colnames(usc)) %>%
    dplyr::mutate(pseudotime_new = usc$pseudotime[cell])
  sp_s <- suppressWarnings(cor(cmp_sub$pseudotime_subset, cmp_sub$pseudotime_new,
                               method = "spearman", use = "complete.obs"))
  pe_s <- suppressWarnings(cor(cmp_sub$pseudotime_subset, cmp_sub$pseudotime_new,
                               method = "pearson", use = "complete.obs"))
  log_msg(sprintf("vs SUBSET-on-old-UMAP: Spearman=%.3f Pearson=%.3f", sp_s, pe_s))
} else {
  cmp_sub <- NULL
  log_msg("Subset object not found, skipping comparison (b).")
}

# Stage-direction check: does uUSC sit early, chondrogenic late?
stage_dir <- usc@meta.data %>%
  dplyr::group_by(stage) %>%
  dplyr::summarise(median_pt = median(pseudotime, na.rm = TRUE),
                   mean_pt = mean(pseudotime, na.rm = TRUE), .groups = "drop")

writeLines(c(
  "Pseudotime nach KOMPLETTER Neu-Integration des epithelialen Subsets (Cluster 5/10/12 entfernt)",
  "================================================================================",
  sprintf("Zellen behalten: %d", ncol(usc)),
  sprintf("Neue Cluster (res 0.6): %d", length(unique(usc$new_cluster))),
  sprintf("Root-Cluster (neue Nummerierung): %s", root_cluster),
  sprintf("Anzahl Lineages: %d", n_lineages),
  "",
  "--- Stage-Richtung (median Pseudotime) ---",
  sprintf("  %-38s %.2f", stage_dir$stage[1], stage_dir$median_pt[1]),
  sprintf("  %-38s %.2f", stage_dir$stage[2], stage_dir$median_pt[2]),
  "",
  "--- (a) vs ORIGINAL-Trajektorie ---",
  sprintf("  Zellebene:      Spearman=%.3f  Pearson=%.3f", sp_o, pe_o),
  sprintf("  Cluster-Median: Spearman=%.3f", rank_sp_o),
  "",
  "--- (b) vs Subset-auf-altem-UMAP ---",
  sprintf("  Zellebene:      Spearman=%.3f  Pearson=%.3f", sp_s, pe_s)
), file.path(out_dir, "pseudotime_reintegrated_comparison_summary.txt"))

# ---------------------------------------------------------
# 9. Figures
# ---------------------------------------------------------
curve_list <- slingCurves(sce)
curve_df <- bind_rows(lapply(seq_along(curve_list), function(i) {
  df <- as.data.frame(curve_list[[i]]$s[curve_list[[i]]$ord, ])
  colnames(df) <- c("UMAP_1", "UMAP_2"); df$Lineage <- paste0("Lineage_", i); df
}))

umap_df <- as.data.frame(Embeddings(usc, "umap"))
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
umap_df$pseudotime  <- usc$pseudotime
umap_df$stage       <- usc$stage
umap_df$cluster     <- usc$seurat_clusters
umap_df$orig_cluster <- usc$orig_cluster

p_pt <- ggplot(umap_df, aes(UMAP_1, UMAP_2, color = pseudotime)) +
  geom_point(size = 0.7) +
  geom_path(data = curve_df, aes(UMAP_1, UMAP_2, group = Lineage),
            inherit.aes = FALSE, colour = "black", linewidth = 0.8) +
  scale_color_viridis_c(option = "plasma", na.value = "grey80") +
  labs(title = "Pseudotime after full re-integration of the epithelial subset",
       subtitle = paste("Clusters 5/10/12 removed, re-integrated de novo | root:",
                        root_cluster, "| lineages:", n_lineages),
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub()
save_pub(p_pt, "Fig_pseudotime_reintegrated_subset.pdf", width = 7, height = 5)

p_stage_umap <- ggplot(umap_df, aes(UMAP_1, UMAP_2, color = stage)) +
  geom_point(size = 0.7, alpha = 0.8) +
  geom_path(data = curve_df, aes(UMAP_1, UMAP_2, group = Lineage),
            inherit.aes = FALSE, colour = "black", linewidth = 0.8) +
  labs(title = "Re-integrated epithelial subset: trajectory overlay by USC state",
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub()
save_pub(p_stage_umap, "Fig_pseudotime_reintegrated_by_stage_umap.pdf", width = 7, height = 5)

p_stage <- VlnPlot(usc, features = "pseudotime", group.by = "stage", pt.size = 0) +
  labs(title = "Pseudotime by USC state (re-integrated subset)", x = NULL, y = "Pseudotime") +
  theme_pub() + NoLegend()
save_pub(p_stage, "Fig_pseudotime_reintegrated_by_stage.pdf", width = 6, height = 5)

p_cluster <- VlnPlot(usc, features = "pseudotime", group.by = "seurat_clusters", pt.size = 0) +
  labs(title = "Pseudotime across new clusters (re-integrated subset)",
       x = "New integrated cluster", y = "Pseudotime") +
  theme_pub() + NoLegend()
save_pub(p_cluster, "Fig_pseudotime_reintegrated_by_cluster.pdf", width = 8, height = 5)

# comparison scatter (a) vs original
p_cmp_o <- ggplot(cmp_orig, aes(pseudotime_orig, pseudotime_new)) +
  geom_point(size = 0.4, alpha = 0.3, colour = "grey30") +
  geom_abline(slope = 1, intercept = 0, colour = "red", linetype = "dashed") +
  labs(title = "Pseudotime: original (all clusters) vs. re-integrated subset",
       subtitle = sprintf("retained cells; Spearman = %.3f", sp_o),
       x = "Pseudotime (original)", y = "Pseudotime (re-integrated)") +
  theme_pub()
save_pub(p_cmp_o, "Fig_pseudotime_reintegrated_vs_orig_scatter.pdf", width = 6, height = 5)

# comparison scatter (b) vs subset-on-old-UMAP
if (!is.null(cmp_sub)) {
  p_cmp_s <- ggplot(cmp_sub, aes(pseudotime_subset, pseudotime_new)) +
    geom_point(size = 0.4, alpha = 0.3, colour = "grey30") +
    geom_abline(slope = 1, intercept = 0, colour = "red", linetype = "dashed") +
    labs(title = "Pseudotime: subset-on-old-UMAP vs. fully re-integrated subset",
         subtitle = sprintf("retained cells; Spearman = %.3f", sp_s),
         x = "Pseudotime (subset on old UMAP)", y = "Pseudotime (re-integrated)") +
    theme_pub()
  save_pub(p_cmp_s, "Fig_pseudotime_reintegrated_vs_subset_scatter.pdf", width = 6, height = 5)
}

saveRDS(usc, file.path(ckpt_dir, "integrated_USC_epithelial_reintegrated_pseudotime.rds"))
log_msg(sprintf("DONE. Outputs in %s", out_dir))
