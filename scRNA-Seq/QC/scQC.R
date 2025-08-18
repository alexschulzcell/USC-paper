library(Matrix)
library(Seurat)
library(dplyr)
library(ggplot2)
library(tibble)
library(patchwork)

load_seurat_from_paths <- function(matrix_path, genes_path, metadata_path, sample_name) {
  expr_mat <- readMM(gzfile(matrix_path))
  gene_info <- read.csv(gzfile(genes_path), header = TRUE, stringsAsFactors = FALSE)
  cell_meta <- read.csv(gzfile(metadata_path), header = TRUE, stringsAsFactors = FALSE)
  
  stopifnot(nrow(gene_info) == ncol(expr_mat))
  stopifnot(nrow(cell_meta) == nrow(expr_mat))
  
  rownames(expr_mat) <- cell_meta$bc_wells
  colnames(expr_mat) <- gene_info$gene_id
  
  cell_meta <- column_to_rownames(cell_meta, var = "bc_wells")
  cell_meta <- cell_meta[rownames(expr_mat), ]
  
  counts_mat <- t(expr_mat)
  rownames(counts_mat) <- make.unique(gene_info$gene_name)
  colnames(counts_mat) <- rownames(cell_meta)
  
  sce <- CreateSeuratObject(counts = counts_mat, meta.data = cell_meta, project = sample_name)
  sce <- NormalizeData(sce, verbose = FALSE)
  sce <- PercentageFeatureSet(sce, pattern = "^MT-", col.name = "percent.mt")
  return(sce)
}


sce_ASU <- load_seurat_from_paths(
  "count_matrix.mtx.gz",
  "all_genes.csv.gz",
  "cell_metadata.csv.gz",
  "AS_U"
)

sce_ASC <- load_seurat_from_paths(
  "count_matrix.mtx.gz",
  "all_genes.csv.gz",
  "cell_metadata.csv.gz",
  "AS_C"
)


plot_qc_metrics <- function(seurat_obj, title_prefix) {
  qc_metrics <- seurat_obj[[]] %>%
    select(nFeature_RNA, nCount_RNA, percent.mt)
  
  thresholds <- qc_metrics %>%
    summarise(
      low_feature = quantile(nFeature_RNA, 0.01),
      high_feature = quantile(nFeature_RNA, 0.99),
      mt_95 = quantile(percent.mt, 0.95)
    )
  
  p1 <- VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3) +
    plot_annotation(title = paste0(title_prefix, " - Violin Plots"))
  
  p2 <- FeatureScatter(seurat_obj, "nCount_RNA", "nFeature_RNA") + ggtitle("Genes vs UMIs")
  p3 <- FeatureScatter(seurat_obj, "nCount_RNA", "percent.mt") + ggtitle("UMIs vs % mito")
  
  p4 <- ggplot(qc_metrics, aes(x = nFeature_RNA)) +
    geom_density(fill = "lightblue") +
    geom_vline(xintercept = thresholds$low_feature, linetype = "dashed", color = "red") +
    geom_vline(xintercept = thresholds$high_feature, linetype = "dashed", color = "red") +
    ggtitle(paste0(title_prefix, " - Gene Count Density"))
  
  p5 <- ggplot(qc_metrics, aes(x = percent.mt)) +
    geom_density(fill = "lightcoral") +
    geom_vline(xintercept = thresholds$mt_95, linetype = "dashed", color = "black") +
    ggtitle(paste0(title_prefix, " - % Mitochondrial Density"))
  
  print(p1)
  print(p2 + p3)
  print(p4)
  print(p5)
  
  return(thresholds)
}


cat("AS-U thresholds:\n")
thresh_ASU <- plot_qc_metrics(sce_ASU, "AS-U")

cat("AS-C thresholds:\n")
thresh_ASC <- plot_qc_metrics(sce_ASC, "AS-C")


cat("Number of cells in AS-U:\t", ncol(sce_ASU), "\n")
cat("Number of cells in AS-C:\t", ncol(sce_ASC), "\n")
