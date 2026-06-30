library(Seurat)
library(dplyr)

ref_path <- "chondro_reference_seurat.rds"
reference <- readRDS(ref_path)


DefaultAssay(reference) <- "RNA"
reference <- NormalizeData(reference, verbose = FALSE)
reference[["percent.mt"]] <- PercentageFeatureSet(reference, pattern = "^MT-")

qc_df <- reference[[]] %>% select(nFeature_RNA, nCount_RNA, percent.mt)
thresh <- qc_df %>% summarise(
  lf = quantile(nFeature_RNA, 0.01),
  hf = quantile(nFeature_RNA, 0.99),
  mt = quantile(percent.mt,  0.95)
)

reference <- subset(
  reference,
  subset = nFeature_RNA > thresh$lf &
    nFeature_RNA < thresh$hf &
    percent.mt    < thresh$mt
)


reference <- FindVariableFeatures(reference, selection.method = "vst", nfeatures = 2000)
reference <- ScaleData(reference, vars.to.regress = c("nCount_RNA", "percent.mt"), verbose = FALSE)
reference <- RunPCA(reference, features = VariableFeatures(reference), verbose = FALSE)
reference <- RunUMAP(reference, dims = 1:20, verbose = FALSE)
reference <- FindNeighbors(reference, dims = 1:20, verbose = FALSE)
reference <- FindClusters(reference, resolution = 0.5, verbose = FALSE)

output_path <- "chondro_reference_seurat_QC_processed.rds"
saveRDS(reference, file = output_path)


