source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))
source(file.path("scRNA-Seq", "revision", "00_revision_style_and_utils.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(future)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

plan("sequential")
options(future.globals.maxSize = 8 * 1024^3)

safe_dir_create("integrated")

uusc <- readRDS(output_path("uUSC_annotation", "uUSC_revision_annotated.rds"))
chusc <- readRDS(output_path("chUSC", "chUSC_revision_seurat.rds"))
reference <- readRDS(output_path("reference", "reference_cartilage_revision.rds"))

uusc$stage <- "Undifferentiated USC"
chusc$stage <- "Chondrogenically differentiated USC"

uusc$uusc_cluster <- Idents(uusc)
chusc$chusc_cluster <- Idents(chusc)

DefaultAssay(uusc) <- "RNA"
DefaultAssay(chusc) <- "RNA"
DefaultAssay(reference) <- "integrated"

obj_list <- list(uusc, chusc)

obj_list <- lapply(obj_list, function(x) {
  DefaultAssay(x) <- "RNA"
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
  x
})

features <- SelectIntegrationFeatures(object.list = obj_list, nfeatures = 3000)

obj_list <- lapply(obj_list, function(x) {
  x <- ScaleData(x, features = features, verbose = FALSE)
  x <- RunPCA(x, features = features, verbose = FALSE)
  x
})

anchors <- FindIntegrationAnchors(
  object.list = obj_list,
  anchor.features = features,
  reduction = "rpca",
  dims = 1:30
)

usc_int <- IntegrateData(anchorset = anchors, dims = 1:30)

DefaultAssay(usc_int) <- "integrated"
usc_int <- ScaleData(usc_int, verbose = FALSE)
usc_int <- RunPCA(usc_int, verbose = FALSE)
usc_int <- FindNeighbors(usc_int, dims = 1:30, verbose = FALSE)
usc_int <- FindClusters(usc_int, resolution = 0.6, verbose = FALSE)
usc_int <- RunUMAP(usc_int, dims = 1:30, verbose = FALSE)

p_stage <- DimPlot(usc_int, group.by = "stage") +
  labs(title = "Integrated single-cell map of undifferentiated and chondrogenic USC states") +
  theme_pub()

p_cluster <- DimPlot(usc_int, label = TRUE, repel = TRUE) +
  labs(title = "Integrated cluster structure after batch correction") +
  theme_pub()

save_pub(p_stage + p_cluster, file.path("integrated", "Fig6_integrated_USC_map.pdf"), width = 12, height = 5)

DefaultAssay(reference) <- "RNA"
DefaultAssay(usc_int) <- "RNA"

reference <- NormalizeData(reference, verbose = FALSE)
usc_int <- NormalizeData(usc_int, verbose = FALSE)

reference <- FindVariableFeatures(reference, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
usc_int   <- FindVariableFeatures(usc_int, selection.method = "vst", nfeatures = 3000, verbose = FALSE)

transfer_features <- intersect(VariableFeatures(reference), VariableFeatures(usc_int))
transfer_features <- intersect(transfer_features, rownames(reference))
transfer_features <- intersect(transfer_features, rownames(usc_int))

if (length(transfer_features) < 200) {
  stop("Too few shared transfer features. Please print length(transfer_features).")
}

reference <- ScaleData(reference, features = transfer_features, verbose = FALSE)
reference <- RunPCA(reference, features = transfer_features, reduction.name = "pca_rna_transfer", verbose = FALSE)

anchors_ref <- FindTransferAnchors(
  reference = reference,
  query = usc_int,
  reference.assay = "RNA",
  query.assay = "RNA",
  normalization.method = "LogNormalize",
  reference.reduction = "pca_rna_transfer",
  features = transfer_features,
  dims = 1:30
)

pred <- TransferData(anchorset = anchors_ref, refdata = reference$seurat_clusters, dims = 1:30)

usc_int$PredictedRefCluster <- pred$predicted.id
usc_int$PredictionScore <- pred$prediction.score.max

p_map <- DimPlot(usc_int, group.by = "PredictedRefCluster", label = TRUE, repel = TRUE) +
  labs(title = "Mapping of USC states to the healthy cartilage reference") +
  theme_pub()

p_score <- FeaturePlot(usc_int, features = "PredictionScore", order = TRUE) +
  labs(title = "Confidence of cartilage reference mapping") +
  theme_pub()

save_pub(p_map + p_score, file.path("integrated", "Fig7_reference_mapping_revision.pdf"), width = 12, height = 5)

map_stage <- usc_int@meta.data %>%
  dplyr::group_by(stage, PredictedRefCluster) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(stage) %>%
  dplyr::mutate(frac = n / sum(n))

write.csv(map_stage, output_path("integrated", "mapping_fraction_by_stage.csv"), row.names = FALSE)

p_stage_bar <- ggplot(map_stage, aes(stage, frac, fill = PredictedRefCluster)) +
  geom_col(position = "fill") +
  scale_y_continuous(labels = percent_format()) +
  labs(title = "Distribution of healthy cartilage reference identities across USC states", x = NULL, y = "Fraction of cells") +
  theme_pub()

save_pub(p_stage_bar, file.path("integrated", "Fig7b_mapping_fraction_by_stage.pdf"), width = 8, height = 5)

p_score_stage <- VlnPlot(usc_int, features = "PredictionScore", group.by = "stage", pt.size = 0) +
  labs(title = "Mapping confidence by USC state", x = NULL, y = "Prediction score") +
  theme_pub()

save_pub(p_score_stage, file.path("integrated", "Fig7c_mapping_confidence_by_stage.pdf"), width = 7, height = 5)

p_score_cluster <- VlnPlot(usc_int, features = "PredictionScore", group.by = "seurat_clusters", pt.size = 0) +
  labs(title = "Mapping confidence by integrated cluster", x = "Integrated cluster", y = "Prediction score") +
  theme_pub()

save_pub(p_score_cluster, file.path("integrated", "Fig7d_mapping_confidence_by_cluster.pdf"), width = 8, height = 5)

map_cluster <- usc_int@meta.data %>%
  dplyr::group_by(seurat_clusters, stage, PredictedRefCluster) %>%
  dplyr::summarise(
    n = dplyr::n(),
    median_prediction_score = median(PredictionScore, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(map_cluster, output_path("integrated", "mapping_summary_by_integrated_cluster.csv"), row.names = FALSE)
write.csv(usc_int@meta.data, output_path("integrated", "integrated_USC_metadata_with_mapping.csv"))
saveRDS(usc_int, output_path("integrated", "integrated_USC_revision_mapped.rds"))

gc()