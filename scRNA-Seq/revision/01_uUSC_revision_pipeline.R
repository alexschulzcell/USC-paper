source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))
source(file.path("scRNA-Seq", "revision", "00_revision_style_and_utils.R"))

safe_dir_create("uUSC")

matrix_path   <- require_input(input_paths$uusc_matrix, "input_paths$uusc_matrix")
genes_path    <- require_input(input_paths$uusc_genes, "input_paths$uusc_genes")
metadata_path <- require_input(input_paths$uusc_metadata, "input_paths$uusc_metadata")

expr_mat  <- readMM(gzfile(matrix_path))
gene_info <- read.csv(gzfile(genes_path), header = TRUE, stringsAsFactors = FALSE)
cell_meta <- read.csv(gzfile(metadata_path), header = TRUE, stringsAsFactors = FALSE)

stopifnot(nrow(gene_info) == ncol(expr_mat))
stopifnot(nrow(cell_meta) == nrow(expr_mat))

rownames(expr_mat) <- cell_meta$bc_wells
colnames(expr_mat) <- gene_info$gene_id
cell_meta2 <- column_to_rownames(cell_meta, var = "bc_wells")
cell_meta2 <- cell_meta2[rownames(expr_mat), ]

counts_mat <- t(expr_mat)
rownames(counts_mat) <- clean_gene_symbols(gene_info$gene_name)
colnames(counts_mat) <- rownames(cell_meta2)

uusc <- CreateSeuratObject(counts = counts_mat, meta.data = cell_meta2, project = "AS_U_scRNA_revision")
uusc[["percent.mt"]] <- PercentageFeatureSet(uusc, pattern = "^MT-")

qc_df <- uusc[[]] %>% select(nFeature_RNA, nCount_RNA, percent.mt)
write.csv(summary(qc_df), output_path("uUSC", "uUSC_qc_summary.csv"))

thresholds <- qc_df %>%
  summarise(
    low_feature = quantile(nFeature_RNA, 0.01),
    high_feature = quantile(nFeature_RNA, 0.99),
    low_count = quantile(nCount_RNA, 0.01),
    high_count = quantile(nCount_RNA, 0.99),
    mt_95 = quantile(percent.mt, 0.95)
  )
write.csv(thresholds, output_path("uUSC", "uUSC_qc_thresholds.csv"), row.names = FALSE)

p_vln <- VlnPlot(uusc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0) & theme_pub()
save_pub(p_vln, file.path("uUSC", "FigS1_uUSC_QC_violin.pdf"), width = 11, height = 4)

p_density1 <- ggplot(qc_df, aes(nFeature_RNA)) +
  geom_density(fill = "grey80") +
  geom_vline(xintercept = thresholds$low_feature, linetype = "dashed") +
  geom_vline(xintercept = thresholds$high_feature, linetype = "dashed") +
  labs(title = "uUSC quality control: detected genes per cell", x = "Detected genes", y = "Density") +
  theme_pub()

p_density2 <- ggplot(qc_df, aes(nCount_RNA)) +
  geom_density(fill = "grey80") +
  geom_vline(xintercept = thresholds$low_count, linetype = "dashed") +
  geom_vline(xintercept = thresholds$high_count, linetype = "dashed") +
  labs(title = "uUSC quality control: transcript counts per cell", x = "UMI counts", y = "Density") +
  theme_pub()

p_density3 <- ggplot(qc_df, aes(percent.mt)) +
  geom_density(fill = "grey80") +
  geom_vline(xintercept = thresholds$mt_95, linetype = "dashed") +
  labs(title = "uUSC quality control: mitochondrial fraction", x = "Percent mitochondrial reads", y = "Density") +
  theme_pub()

save_pub(p_density1 + p_density2 + p_density3, file.path("uUSC", "FigS2_uUSC_QC_density.pdf"), width = 14, height = 4)

uusc <- subset(
  uusc,
  subset = nFeature_RNA > thresholds$low_feature &
    nFeature_RNA < thresholds$high_feature &
    nCount_RNA > thresholds$low_count &
    nCount_RNA < thresholds$high_count &
    percent.mt < thresholds$mt_95
)

uusc <- NormalizeData(uusc, verbose = FALSE)
uusc <- FindVariableFeatures(uusc, selection.method = "vst", nfeatures = 3000)
uusc <- ScaleData(uusc, vars.to.regress = "percent.mt", verbose = FALSE)
uusc <- RunPCA(uusc, features = VariableFeatures(uusc), verbose = FALSE)
uusc <- FindNeighbors(uusc, dims = 1:20, verbose = FALSE)
uusc <- FindClusters(uusc, resolution = 0.5, verbose = FALSE)
uusc <- RunUMAP(uusc, dims = 1:20, verbose = FALSE)

uusc_markers <- FindAllMarkers(uusc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(uusc_markers, output_path("uUSC", "uUSC_markers_all_clusters.csv"), row.names = FALSE)

uusc_top10 <- uusc_markers %>% group_by(cluster) %>% slice_max(order_by = avg_log2FC, n = 10)
write.csv(uusc_top10, output_path("uUSC", "uUSC_top10_markers_per_cluster.csv"), row.names = FALSE)

p_umap <- DimPlot(uusc, reduction = "umap", label = TRUE, repel = TRUE) +
  labs(
    title = "Single-cell transcriptional landscape of undifferentiated urine-derived stem cells",
    subtitle = "Reprocessed without regression of transcript count"
  ) +
  theme_pub()

save_pub(p_umap, file.path("uUSC", "Fig1_uUSC_UMAP_revision.pdf"), width = 7, height = 5)

saveRDS(uusc, output_path("uUSC", "uUSC_revision_seurat.rds"))