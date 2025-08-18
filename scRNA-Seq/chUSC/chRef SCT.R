library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(viridis)  


ref_path <- "chondro_reference_seurat_QC_processed.rds"
reference <- readRDS(ref_path)
ref_dir <- dirname(ref_path)


reference <- JoinLayers(reference, assay = "RNA", overwrite = TRUE)
counts_ref <- GetAssayData(reference, assay = "RNA", layer = "counts")
meta_ref   <- reference@meta.data
reference <- CreateSeuratObject(
  counts    = counts_ref,
  meta.data = meta_ref,
  project   = "Cartilage_Normal"
)


reference <- SCTransform(
  reference,
  vars.to.regress = c("nCount_RNA","percent.mt"),
  verbose = FALSE
  
)

reference <- RunPCA(reference, verbose = FALSE)
reference <- FindNeighbors(reference, dims = 1:30)
reference <- FindClusters(reference, resolution = 0.5)
reference <- RunUMAP(reference, dims = 1:30)

DefaultAssay(reference) <- "SCT"
key_markers <- c("SOX9","COMP","COL2A1","COL10A1")
p_dot <- DotPlot(reference, features = key_markers) +
  scale_color_gradientn(
    colors = c("#66A3FF","white","#F66666"),
    name   = "Expression"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title  = element_text(face = "bold", hjust = 0.5)
  ) +
  ggtitle("Markers Across Cartilage Reference (SCT)")
print(p_dot)

saveRDS(
  reference,
  file.path(ref_dir, "reference_cartilage_SCT.rds")
)
