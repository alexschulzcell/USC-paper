
library(Matrix)
library(Seurat)
library(dplyr)
library(ggplot2)
library(tibble)
library(patchwork)
library(scales)         
library(monocle3)       
library(SeuratWrappers) 

# Please use the data of chondrogenic USCs here:
matrix_path   <- "count_matrix.mtx.gz"
genes_path    <- "all_genes.csv.gz"
metadata_path <- "cell_metadata.csv.gz"

expr_mat  <- readMM(gzfile(matrix_path))
gene_info <- read.csv(gzfile(genes_path), header = TRUE, stringsAsFactors = FALSE)
cell_meta <- read.csv(gzfile(metadata_path), header = TRUE, stringsAsFactors = FALSE)
stopifnot(nrow(gene_info) == ncol(expr_mat), nrow(cell_meta) == nrow(expr_mat))
rownames(expr_mat) <- cell_meta$bc_wells
colnames(expr_mat) <- gene_info$gene_id
cell_meta2 <- column_to_rownames(cell_meta, var = "bc_wells")[rownames(expr_mat), ]
counts_mat <- t(expr_mat)
gene_symbols <- make.unique(gene_info$gene_name)
rownames(counts_mat) <- gene_symbols
colnames(counts_mat) <- rownames(cell_meta2)

sce <- CreateSeuratObject(counts = counts_mat, meta.data = cell_meta2, project = "AS_C_scRNA")
sce <- NormalizeData(sce, verbose = FALSE)
sce <- PercentageFeatureSet(sce, pattern = "^MT-", col.name = "percent.mt")

qc <- sce[[]] %>% select(nFeature_RNA, nCount_RNA, percent.mt)
thresh <- qc %>% summarise(
  lf = quantile(nFeature_RNA, .01),
  hf = quantile(nFeature_RNA, .99),
  mt = quantile(percent.mt, .95)
)
sce <- subset(sce, subset = nFeature_RNA > thresh$lf & nFeature_RNA < thresh$hf & percent.mt < thresh$mt)


sce <- FindVariableFeatures(sce, selection.method = "vst", nfeatures = 2000)
sce <- ScaleData(sce, vars.to.regress = c("nCount_RNA", "percent.mt"))
sce <- RunPCA(sce, features = VariableFeatures(sce))
sce <- RunUMAP(sce, dims = 1:20)
sce <- FindNeighbors(sce, dims = 1:20)
sce <- FindClusters(sce, resolution = 0.5)

markers <- FindAllMarkers(sce, only.pos = TRUE, min.pct = 0.25)
top1 <- markers %>% group_by(cluster) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 1)
top1_genes <- setNames(top1$gene, top1$cluster)
sce$top_marker <- plyr::mapvalues(as.character(Idents(sce)), from = names(top1_genes), to = top1_genes)
DimPlot(sce, group.by = "top_marker", label = TRUE) + 
  ggtitle("UMAP of chondroUSCs (Top marker)")

sce_undiff <- readRDS("AS_U_scRNA_seurat_thresholded.rds") # this is from the undifferentiated pipeline
sce_chondro <- sce 

sce_undiff$stage <- "undiff"
sce_chondro$stage <- "chondrogenic"

merged_sce <- merge(sce_undiff, y = sce_chondro, add.cell.ids = c("Undiff", "Chondro"), project = "USC_Diff")

merged_sce <- NormalizeData(merged_sce)
merged_sce <- FindVariableFeatures(merged_sce, selection.method = "vst", nfeatures = 2000)
merged_sce <- ScaleData(merged_sce, vars.to.regress = c("nCount_RNA", "percent.mt"))
merged_sce <- RunPCA(merged_sce)
merged_sce <- RunUMAP(merged_sce, dims = 1:20)
merged_sce <- FindNeighbors(merged_sce, dims = 1:20)
merged_sce <- FindClusters(merged_sce, resolution = 0.5)

DimPlot(merged_sce, group.by = "stage") + 
  ggtitle("UMAP of USCs + chondroUSCs")
saveRDS(merged_sce, file = "merged_USC_seurat.rds")

