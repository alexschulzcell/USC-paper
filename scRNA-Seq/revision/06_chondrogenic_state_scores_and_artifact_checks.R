source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))
source(file.path("scRNA-Seq", "revision", "00_revision_style_and_utils.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(pheatmap)
  library(ggplot2)
  library(tidyr)
  library(dplyr)
})

safe_dir_create("state_scores")

usc <- readRDS(output_path("integrated", "integrated_USC_revision_mapped.rds"))
DefaultAssay(usc) <- "RNA"

signatures <- list(
  Homeostatic_Articular = c("PRG4", "CILP", "FRZB", "CRTAC1", "MATN3"),
  Mature_Chondrocyte = c("SOX9", "SOX5", "SOX6", "COL2A1", "ACAN", "COMP"),
  Hypertrophic = c("COL10A1", "RUNX2", "MMP13", "SPP1", "IBSP", "ALPL"),
  Fibrochondrocyte = c("COL1A1", "COL1A2", "THY1", "DCN", "LUM"),
  Fibroblast = c("COL1A1", "COL1A2", "DCN", "LUM", "THY1", "FBLN1"),
  Smooth_Muscle_Contractile = c("ACTA2", "TAGLN", "CNN1", "MYL9", "TPM2", "CALD1"),
  Mesenchymal = c("VIM", "ENG", "NT5E", "THY1", "CXCL14", "COL1A1")
)

signatures <- lapply(signatures, function(x) intersect(x, rownames(usc)))
signatures <- signatures[sapply(signatures, length) >= 3]

for (nm in names(signatures)) {
  usc <- AddModuleScore(usc, features = list(signatures[[nm]]), name = paste0(nm, "_score"))
}

score_cols <- grep("_score1$", colnames(usc@meta.data), value = TRUE)

meta <- usc@meta.data
meta$cluster <- usc$seurat_clusters

cluster_scores <- data.frame()

for (cl in unique(meta$cluster)) {
  cells <- rownames(meta)[meta$cluster == cl]
  vals <- apply(meta[cells, score_cols, drop = FALSE], 2, median, na.rm = TRUE)
  tmp <- data.frame(cluster = cl, t(vals))
  cluster_scores <- rbind(cluster_scores, tmp)
}

write.csv(cluster_scores, output_path("state_scores", "integrated_cluster_state_scores.csv"), row.names = FALSE)

mat <- as.matrix(cluster_scores[, -1])
rownames(mat) <- paste0("Cluster_", cluster_scores$cluster)

pdf(output_path("state_scores", "Fig8_cluster_state_score_heatmap.pdf"), width = 10, height = 5)
pheatmap(
  mat,
  scale = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "Chondrogenic and artifact lineage signatures across USC clusters"
)
dev.off()

plot_df <- meta[, c("seurat_clusters", "stage", score_cols)]
plot_df <- pivot_longer(plot_df, cols = score_cols, names_to = "signature", values_to = "score")

p_box <- ggplot(plot_df, aes(seurat_clusters, score, fill = stage)) +
  geom_boxplot(outlier.size = 0.1) +
  facet_wrap(~signature, scales = "free_y", ncol = 2) +
  labs(title = "Competing lineage signatures across integrated USC clusters", x = "Cluster", y = "Module score") +
  theme_pub()

save_pub(p_box, file.path("state_scores", "Fig8b_competing_lineage_signatures.pdf"), width = 12, height = 8)

feature_genes <- unique(unlist(signatures))

p_dot <- DotPlot(usc, features = feature_genes, group.by = "seurat_clusters") +
  RotatedAxis() +
  labs(title = "Key lineage markers across integrated USC clusters") +
  theme_pub()

save_pub(p_dot, file.path("state_scores", "Fig8c_key_lineage_marker_dotplot.pdf"), width = 14, height = 7)

saveRDS(usc, output_path("state_scores", "integrated_USC_revision_scored.rds"))
gc()