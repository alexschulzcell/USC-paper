
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(viridis)   


raw_usc_path <- "merged_USC_seurat.rds"
raw_usc <- readRDS(raw_usc_path)
usc_dir <- dirname(raw_usc_path)
ref_path <- "chondro_reference_seurat_QC_processed.rds"
ref_dir <- dirname(ref_path)



raw_usc <- JoinLayers(raw_usc, assay = "RNA", overwrite = TRUE)
raw_usc[["percent.mt"]] <- PercentageFeatureSet(raw_usc, pattern = "^MT-")

usc <- SCTransform(
  raw_usc,
  vars.to.regress = c("nCount_RNA","percent.mt"),
  verbose = FALSE
)

usc <- RunPCA(usc, verbose = FALSE)
usc <- FindNeighbors(usc, dims = 1:30)
usc <- FindClusters(usc, resolution = 0.5)
usc <- RunUMAP(usc, dims = 1:30)


reference <- readRDS(file.path(ref_dir, "reference_cartilage_SCT.rds"))


features <- SelectIntegrationFeatures(
  object.list = list(reference, usc),
  nfeatures   = 3000
)
anchors <- FindTransferAnchors(
  reference            = reference,
  query                = usc,
  normalization.method = "SCT",
  reference.reduction  = "pca",
  reduction            = "pcaproject",
  features             = features,
  dims                 = 1:30
)

pred <- TransferData(
  anchorset = anchors,
  refdata   = reference$seurat_clusters,
  dims      = 1:30
)
usc$PredictedRefCluster <- pred$predicted.id
usc$PredictionScore     <- pred$prediction.score.max

saveRDS(usc, file.path(usc_dir, "usc_mapped_to_cartilage_normal_SCT.rds"))


gg1 <- DimPlot(usc, reduction="umap", group.by="stage", label=TRUE, label.size=6) +
  ggtitle("USC: Undiff vs Chondrogenic (SCT)") +
  theme_minimal(base_size=16) +
  theme(
    axis.text       = element_text(size = 14),
    axis.title      = element_text(size = 16),
    plot.title      = element_text(size = 18, face = "bold", hjust = 0.5),
    legend.text     = element_text(size = 14),
    legend.title    = element_text(size = 16)
  )

gg2 <- DimPlot(usc, reduction="umap", group.by="PredictedRefCluster", label=TRUE, label.size=6) +
  ggtitle("Mapped to Cartilage (SCT)") +
  theme_minimal(base_size=16) +
  theme(
    axis.text       = element_text(size = 14),
    axis.title      = element_text(size = 16),
    plot.title      = element_text(size = 18, face = "bold", hjust = 0.5),
    legend.text     = element_text(size = 14),
    legend.title    = element_text(size = 16)
  )

gg3 <- FeaturePlot(usc, reduction="umap", features="PredictionScore", order=TRUE) +
  ggtitle("Transfer Confidence (SCT)") +
  scale_color_viridis_c(option="plasma", name = "Confidence") +
  theme_minimal(base_size=16) +
  theme(
    axis.text       = element_text(size = 14),
    axis.title      = element_text(size = 16),
    plot.title      = element_text(size = 18, face = "bold", hjust = 0.5),
    legend.text     = element_text(size = 14),
    legend.title    = element_text(size = 16)
  )

heat_df <- as.data.frame(prop.table(table(usc$seurat_clusters, usc$PredictedRefCluster), margin=1))
gg4 <- ggplot(heat_df, aes(x=Var2, y=Var1, fill=Freq)) +
  geom_tile(color="white") +
  scale_fill_viridis_c(option="inferno", direction=-1, name = "Proportion") +
  theme_minimal(base_size=16) +
  labs(title="USC vs Cartilage Mapping", x="Reference Cluster", y="USC Cluster") +
  theme(
    axis.text.x     = element_text(size=14, angle=45, hjust=1),
    axis.text.y     = element_text(size=14),
    axis.title      = element_text(size=16),
    plot.title      = element_text(size = 18, face = "bold", hjust = 0.5),
    legend.text     = element_text(size = 14),
    legend.title    = element_text(size = 16)
  )

print(gg1 + gg2 + plot_layout(ncol=2))
print(gg3)
print(gg4)

message("Reference, USC mapping, and visualizations complete. SCT files saved.")

df_conf <- usc@meta.data %>%
  filter(stage == "chondrogenic") %>%
  group_by(PredictedRefCluster) %>%
  summarize(
    mean_conf = mean(PredictionScore, na.rm = TRUE),
    n_cells   = n()
  ) %>%
  arrange(desc(mean_conf))

print(df_conf)


cat("\nTop predicted cartilage cluster for chondrogenic USCs:\n")
print(df_conf[1, ])
