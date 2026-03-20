source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))
source(file.path("scRNA-Seq", "revision", "00_revision_style_and_utils.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(future)
  library(stringr)
  library(pheatmap)
})

plan("sequential")
options(future.globals.maxSize = 20 * 1024^3)

safe_dir_create("reference")

data_dir <- require_input(input_paths$cartilage_reference_dir, "input_paths$cartilage_reference_dir")

cartnorm_samples <- c(
  "GSM6797148_CartNorm1",
  "GSM6797149_CartNorm2",
  "GSM6797150_CartNorm3",
  "GSM6797151_CartNorm4",
  "GSM6797152_CartNorm5",
  "GSM6797153_CartNorm6"
)

load_sample <- function(sample_id, tissue_label, condition_label, max_cells = 4000) {
  matrix_path   <- file.path(data_dir, paste0(sample_id, "_matrix.mtx.gz"))
  features_path <- file.path(data_dir, paste0(sample_id, "_features.tsv.gz"))
  barcodes_path <- file.path(data_dir, paste0(sample_id, "_barcodes.tsv.gz"))
  
  mat <- ReadMtx(mtx = matrix_path, features = features_path, cells = barcodes_path)
  
  seu <- CreateSeuratObject(
    counts = mat,
    project = sample_id,
    min.cells = 3,
    min.features = 200
  )
  
  seu$sample <- sample_id
  seu$tissue <- tissue_label
  seu$condition <- condition_label
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  
  seu <- subset(
    seu,
    subset = nFeature_RNA >= 300 &
      nCount_RNA >= 500 &
      percent.mt < 15
  )
  
  if (!is.null(max_cells) && ncol(seu) > max_cells) {
    set.seed(123)
    keep_cells <- sample(colnames(seu), max_cells)
    seu <- subset(seu, cells = keep_cells)
  }
  
  seu <- SCTransform(
    seu,
    vars.to.regress = "percent.mt",
    variable.features.n = 3000,
    return.only.var.genes = FALSE,
    verbose = FALSE
  )
  
  seu
}

ref_list <- lapply(cartnorm_samples, function(s) {
  load_sample(
    sample_id = s,
    tissue_label = "Cartilage",
    condition_label = "Normal",
    max_cells = 4000
  )
})

features <- SelectIntegrationFeatures(object.list = ref_list, nfeatures = 3000)

ref_list <- PrepSCTIntegration(object.list = ref_list, anchor.features = features, verbose = FALSE)

anchors <- FindIntegrationAnchors(
  object.list = ref_list,
  normalization.method = "SCT",
  anchor.features = features,
  dims = 1:30,
  verbose = FALSE
)

reference <- IntegrateData(anchorset = anchors, normalization.method = "SCT", dims = 1:30, verbose = FALSE)

reference <- RunPCA(reference, verbose = FALSE)
reference <- FindNeighbors(reference, dims = 1:30, verbose = FALSE)
reference <- FindClusters(reference, resolution = 0.5, verbose = FALSE)
reference <- RunUMAP(reference, dims = 1:30, verbose = FALSE)

saveRDS(reference, output_path("reference", "reference_cartilage_norm_only.rds"))

ref_markers <- FindAllMarkers(
  reference,
  assay = "SCT",
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
write.csv(ref_markers, output_path("reference", "reference_markers_all_clusters.csv"), row.names = FALSE)

chondro_panels <- list(
  Homeostatic_Articular = c("PRG4", "CILP", "FRZB", "CRTAC1", "MATN3"),
  Mature_Chondrocyte = c("SOX9", "SOX5", "SOX6", "COL2A1", "ACAN", "COMP"),
  Hypertrophic = c("COL10A1", "RUNX2", "MMP13", "SPP1", "IBSP", "ALPL"),
  Fibrochondrocyte = c("COL1A1", "COL1A2", "THY1", "DCN", "LUM"),
  Proliferative = c("MKI67", "TOP2A", "UBE2C", "BIRC5")
)

chondro_panels <- lapply(chondro_panels, function(x) intersect(x, rownames(reference)))
chondro_panels <- chondro_panels[sapply(chondro_panels, length) >= 3]

for (nm in names(chondro_panels)) {
  reference <- AddModuleScore(reference, features = list(chondro_panels[[nm]]), name = paste0(nm, "_score"))
}

score_cols <- grep("_score1$", colnames(reference@meta.data), value = TRUE)
ref_scores <- median_by_cluster(reference, score_cols)

write.csv(ref_scores, output_path("reference", "reference_cluster_subtype_scores.csv"), row.names = FALSE)

mat <- as.matrix(ref_scores[, -1, drop = FALSE])
rownames(mat) <- paste0("RefCluster_", ref_scores$cluster)

pdf(output_path("reference", "Fig5_reference_subtype_scores.pdf"), width = 9, height = 5)
pheatmap(
  mat,
  scale = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "Subtype scores across healthy cartilage reference clusters"
)
dev.off()

p_ref1 <- DimPlot(reference, reduction = "umap", label = TRUE, repel = TRUE, group.by = "seurat_clusters") +
  labs(title = "Integrated healthy human cartilage reference") +
  theme_pub()

p_ref2 <- DimPlot(reference, reduction = "umap", group.by = "sample") +
  labs(title = "Healthy cartilage reference by sample") +
  theme_pub()

save_pub(p_ref1 + p_ref2, file.path("reference", "Fig5_reference_UMAP.pdf"), width = 12, height = 5)

saveRDS(reference, output_path("reference", "reference_cartilage_revision.rds"))
gc()