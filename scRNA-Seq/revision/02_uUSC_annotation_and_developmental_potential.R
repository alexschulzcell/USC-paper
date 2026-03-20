source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))
source(file.path("scRNA-Seq", "revision", "00_revision_style_and_utils.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(CytoTRACE2)
  library(pheatmap)
  library(msigdbr)
  library(fgsea)
  library(FNN)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

safe_dir_create("uUSC_annotation")

uusc <- readRDS(output_path("uUSC", "uUSC_revision_seurat.rds"))
DefaultAssay(uusc) <- "RNA"

marker_panels <- list(
  PEC = c("PAX8", "PAX2", "CLDN1", "CLDN2", "KRT8", "KRT18", "EPCAM", "CD24", "ANXA3", "AKAP12"),
  PT = c("LRP2", "CUBN", "SLC34A1", "AQP1", "ALDOB", "SLC5A2"),
  DTL = c("AQP1", "SLC14A2", "CLDN10"),
  TAL = c("UMOD", "SLC12A1", "KCNJ1"),
  Urothelial = c("KRT13", "KRT17", "KRT19", "UPK1A", "UPK2", "UPK3A", "EPCAM"),
  Stromal_Fibroblast = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "THY1"),
  Smooth_Muscle = c("ACTA2", "TAGLN", "CNN1", "MYL9", "TPM2", "CALD1"),
  Cycling = c("MKI67", "TOP2A", "UBE2C", "CENPF", "PCNA", "TYMS")
)

marker_panels <- lapply(marker_panels, function(x) intersect(x, rownames(uusc)))
marker_panels <- marker_panels[sapply(marker_panels, length) >= 3]

for (nm in names(marker_panels)) {
  uusc <- AddModuleScore(
    object = uusc,
    features = list(marker_panels[[nm]]),
    name = paste0(nm, "_score")
  )
}

score_cols <- grep("_score1$", colnames(uusc@meta.data), value = TRUE)

cluster_scores <- median_by_cluster(uusc, score_cols)
write.csv(cluster_scores, output_path("uUSC_annotation", "uUSC_cluster_module_scores.csv"), row.names = FALSE)

score_mat <- as.matrix(cluster_scores[, -1, drop = FALSE])
rownames(score_mat) <- paste0("Cluster_", cluster_scores$cluster)

pdf(output_path("uUSC_annotation", "Fig2_uUSC_cluster_identity_heatmap.pdf"), width = 9, height = 5)
pheatmap(
  score_mat,
  scale = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "uUSC cluster annotation by marker panels"
)
dev.off()

plot_genes <- unique(unlist(marker_panels))
plot_genes <- plot_genes[plot_genes %in% rownames(uusc)]

p_dot <- DotPlot(uusc, features = plot_genes) +
  RotatedAxis() +
  labs(
    title = "Renal and stromal marker panels across uUSC clusters",
    subtitle = "Cluster annotation is based on marker panels rather than single genes",
    x = NULL,
    y = NULL
  ) +
  theme_pub()

save_pub(p_dot, file.path("uUSC_annotation", "Fig2b_uUSC_marker_panel_dotplot.pdf"), width = 14, height = 7)

rm(score_mat, cluster_scores, plot_genes)
gc()

uusc <- CellCycleScoring(
  object = uusc,
  s.features = cc.genes$s.genes,
  g2m.features = cc.genes$g2m.genes,
  set.ident = FALSE
)

uusc$CyclingScore <- rowMeans(cbind(uusc$S.Score, uusc$G2M.Score))

uusc <- FindVariableFeatures(uusc, selection.method = "vst", nfeatures = 3000)

counts_mat <- SeuratObject::LayerData(uusc, assay = "RNA", layer = "counts")
hvg <- intersect(VariableFeatures(uusc), rownames(counts_mat))
counts_hvg <- counts_mat[hvg, , drop = FALSE]

set.seed(123)
cells_by_cluster <- split(colnames(uusc), Idents(uusc))
max_cells_per_cluster <- 300

ct2_cells <- unlist(lapply(cells_by_cluster, function(x) {
  if (length(x) <= max_cells_per_cluster) x else sample(x, max_cells_per_cluster)
}), use.names = FALSE)

write.csv(
  data.frame(cell = ct2_cells, cluster = as.character(Idents(uusc)[ct2_cells])),
  output_path("uUSC_annotation", "CytoTRACE2_sampled_cells.csv"),
  row.names = FALSE
)

counts_ct2 <- counts_hvg[, ct2_cells, drop = FALSE]
counts_ct2_dense <- as.matrix(counts_ct2)

ct2 <- cytotrace2(input = counts_ct2_dense, is_seurat = FALSE, species = "human")

rm(counts_ct2_dense, counts_ct2)
gc()

ct2_df <- as.data.frame(ct2)

cell_col <- intersect(c("barcode", "cell_id", "cell", "Cell", "cells"), colnames(ct2_df))
if (length(cell_col) > 0) rownames(ct2_df) <- ct2_df[[cell_col[1]]]

if (is.null(rownames(ct2_df)) ||
    any(is.na(rownames(ct2_df))) ||
    all(rownames(ct2_df) %in% as.character(seq_len(nrow(ct2_df))))) {
  if (nrow(ct2_df) == length(ct2_cells)) rownames(ct2_df) <- ct2_cells
}

score_col <- grep("CytoTRACE2_Score|score", colnames(ct2_df), value = TRUE, ignore.case = TRUE)[1]
cat_col   <- grep("CytoTRACE2_Category|category|potency|state", colnames(ct2_df), value = TRUE, ignore.case = TRUE)[1]

if (is.na(score_col) || length(score_col) == 0) {
  stop("Could not identify the CytoTRACE2 score column. Please print colnames(ct2_df).")
}

uusc$CytoTRACE2_Score_subset <- NA_real_
common_cells <- intersect(colnames(uusc), rownames(ct2_df))
uusc$CytoTRACE2_Score_subset[match(common_cells, colnames(uusc))] <- ct2_df[common_cells, score_col]

if (!is.na(cat_col) && length(cat_col) > 0) {
  uusc$CytoTRACE2_Potency_subset <- NA_character_
  uusc$CytoTRACE2_Potency_subset[match(common_cells, colnames(uusc))] <- as.character(ct2_df[common_cells, cat_col])
}

if (!"pca" %in% names(uusc@reductions)) {
  uusc <- ScaleData(uusc, vars.to.regress = "percent.mt", verbose = FALSE)
  uusc <- RunPCA(uusc, features = VariableFeatures(uusc), verbose = FALSE)
}

emb <- Embeddings(uusc, "pca")[, 1:20, drop = FALSE]
train_cells <- intersect(rownames(ct2_df), rownames(emb))
test_cells <- rownames(emb)

train_emb <- emb[train_cells, , drop = FALSE]
test_emb <- emb[test_cells, , drop = FALSE]
train_score <- ct2_df[train_cells, score_col]

knn <- FNN::get.knnx(data = train_emb, query = test_emb, k = 15)

pred_score <- apply(knn$nn.index, 1, function(ix) mean(train_score[ix], na.rm = TRUE))
names(pred_score) <- test_cells

uusc$CytoTRACE2_Score_projected <- pred_score[colnames(uusc)]
uusc$CytoTRACE2_Score <- uusc$CytoTRACE2_Score_projected

if (!is.na(cat_col) && length(cat_col) > 0) {
  train_cat <- as.character(ct2_df[train_cells, cat_col])
  
  pred_cat <- apply(knn$nn.index, 1, function(ix) {
    tab <- table(train_cat[ix])
    names(tab)[which.max(tab)]
  })
  names(pred_cat) <- test_cells
  
  uusc$CytoTRACE2_Potency_projected <- pred_cat[colnames(uusc)]
}

write.csv(
  data.frame(
    cell = colnames(uusc),
    cluster = as.character(Idents(uusc)),
    CytoTRACE2_Score = uusc$CytoTRACE2_Score,
    sampled_for_CytoTRACE2 = colnames(uusc) %in% ct2_cells
  ),
  output_path("uUSC_annotation", "CytoTRACE2_projected_scores.csv"),
  row.names = FALSE
)

gc()

cor_df <- FetchData(
  uusc,
  vars = c("CytoTRACE2_Score", "S.Score", "G2M.Score", "CyclingScore", "nCount_RNA", "nFeature_RNA", "percent.mt")
)

cor_tab <- data.frame(
  variable = colnames(cor_df)[-1],
  spearman_rho = sapply(colnames(cor_df)[-1], function(v) {
    cor(cor_df$CytoTRACE2_Score, cor_df[[v]], method = "spearman", use = "pairwise.complete.obs")
  })
)

write.csv(cor_tab, output_path("uUSC_annotation", "CytoTRACE2_spearman_correlations.csv"), row.names = FALSE)

p1 <- FeaturePlot(uusc, features = "CytoTRACE2_Score", order = TRUE) +
  labs(title = "Relative developmental potential across uUSC states") +
  theme_pub()

p2 <- ggplot(cor_df, aes(CyclingScore, CytoTRACE2_Score)) +
  geom_point(size = 0.3, alpha = 0.3) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    title = "CytoTRACE2 is interpreted relative to proliferative state",
    x = "Cycling score",
    y = "CytoTRACE2 score"
  ) +
  theme_pub()

p3 <- VlnPlot(uusc, features = "CytoTRACE2_Score", group.by = "seurat_clusters", pt.size = 0) +
  labs(title = "Relative developmental potential by uUSC cluster", x = "Cluster", y = "CytoTRACE2 score") +
  theme_pub()

save_pub(p1 + p2 + p3, file.path("uUSC_annotation", "Fig3_uUSC_developmental_potential.pdf"), width = 14, height = 5)

rm(cor_df, cor_tab, ct2, ct2_df, knn, emb, train_emb, test_emb, train_score, pred_score)
gc()

hallmark <- msigdbr(species = "Homo sapiens", category = "H")
hallmark_list <- split(hallmark$gene_symbol, hallmark$gs_name)

markers <- read.csv(output_path("uUSC", "uUSC_markers_all_clusters.csv"))

fgsea_res <- lapply(unique(markers$cluster), function(cl) {
  tmp <- markers[markers$cluster == cl, , drop = FALSE]
  ranks <- tmp$avg_log2FC
  names(ranks) <- tmp$gene
  ranks <- ranks[!is.na(ranks)]
  ranks <- sort(ranks, decreasing = TRUE)
  
  out <- fgsea(pathways = hallmark_list, stats = ranks, minSize = 10, maxSize = 500)
  out$cluster <- cl
  out
})

fgsea_df <- as.data.frame(bind_rows(fgsea_res))
list_cols <- sapply(fgsea_df, is.list)
fgsea_df[list_cols] <- lapply(fgsea_df[list_cols], function(x) sapply(x, function(y) paste(y, collapse = ";")))

write.csv(fgsea_df, output_path("uUSC_annotation", "uUSC_cluster_hallmark_fgsea.csv"), row.names = FALSE)

saveRDS(uusc, output_path("uUSC_annotation", "uUSC_revision_annotated.rds"))