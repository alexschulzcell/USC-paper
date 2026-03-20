source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))
source(file.path("scRNA-Seq", "revision", "00_revision_style_and_utils.R"))

safe_dir_create("chUSC")

matrix_path   <- require_input(input_paths$chusc_matrix, "input_paths$chusc_matrix")
genes_path    <- require_input(input_paths$chusc_genes, "input_paths$chusc_genes")
metadata_path <- require_input(input_paths$chusc_metadata, "input_paths$chusc_metadata")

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

chusc <- CreateSeuratObject(counts = counts_mat, meta.data = cell_meta2, project = "AS_C_scRNA_revision")
chusc[["percent.mt"]] <- PercentageFeatureSet(chusc, pattern = "^MT-")

qc_df <- chusc[[]] %>% select(nFeature_RNA, nCount_RNA, percent.mt)
thresholds <- qc_df %>% summarise(
  low_feature = quantile(nFeature_RNA, 0.01),
  high_feature = quantile(nFeature_RNA, 0.99),
  low_count = quantile(nCount_RNA, 0.01),
  high_count = quantile(nCount_RNA, 0.99),
  mt_95 = quantile(percent.mt, 0.95)
)
write.csv(thresholds, output_path("chUSC", "chUSC_qc_thresholds.csv"), row.names = FALSE)

chusc <- subset(
  chusc,
  subset = nFeature_RNA > thresholds$low_feature &
    nFeature_RNA < thresholds$high_feature &
    nCount_RNA > thresholds$low_count &
    nCount_RNA < thresholds$high_count &
    percent.mt < thresholds$mt_95
)

chusc <- NormalizeData(chusc, verbose = FALSE)
chusc <- FindVariableFeatures(chusc, selection.method = "vst", nfeatures = 3000)
chusc <- ScaleData(chusc, vars.to.regress = "percent.mt", verbose = FALSE)
chusc <- RunPCA(chusc, features = VariableFeatures(chusc), verbose = FALSE)
chusc <- FindNeighbors(chusc, dims = 1:20, verbose = FALSE)
chusc <- FindClusters(chusc, resolution = 0.5, verbose = FALSE)
chusc <- RunUMAP(chusc, dims = 1:20, verbose = FALSE)

chusc_markers <- FindAllMarkers(chusc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(chusc_markers, output_path("chUSC", "chUSC_markers_all_clusters.csv"), row.names = FALSE)

p_umap <- DimPlot(chusc, reduction = "umap", label = TRUE, repel = TRUE) +
  labs(title = "Single-cell transcriptional landscape after chondrogenic differentiation") +
  theme_pub()

save_pub(p_umap, file.path("chUSC", "Fig4_chUSC_UMAP_revision.pdf"), width = 7, height = 5)

saveRDS(chusc, output_path("chUSC", "chUSC_revision_seurat.rds"))