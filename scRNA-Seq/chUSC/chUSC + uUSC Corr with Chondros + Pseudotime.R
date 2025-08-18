library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)


reference <- readRDS("reference_cartilage_SCT.rds")
usc       <- readRDS("usc_mapped_to_cartilage_normal_SCT.rds")

Idents(reference) <- reference$seurat_clusters

usc$cl4_like <- with(usc@meta.data,
                     PredictedRefCluster == "4" & PredictionScore > 0.7)

p2 <- DimPlot(usc, group.by = "cl4_like", cols = c("grey80","tomato3")) +
  ggtitle("USCs mapping to chRef cluster 4")

print(p2)


frac_table <- usc@meta.data %>%
  group_by(stage) %>%
  summarize(
    total   = n(),
    cl4_n   = sum(cl4_like),
    frac    = cl4_n / total
  )
print(frac_table)


p_bar <- ggplot(frac_table, aes(x = stage, y = frac, fill = stage)) +
  geom_col() +
  scale_y_continuous(labels = scales::percent_format(1)) +
  labs(
    title = "cluster 4–like cells by USC stage",
    x = "Stage",
    y = "Mapping to chRef cluster 4 [%]"
  ) +
  theme_minimal(base_size = 16) +  
  theme(
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),  
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12)
  )

print(p_bar)


library(Seurat)
library(ggplot2)
library(viridis)


DefaultAssay(usc) <- "SCT"
DefaultAssay(reference) <- "SCT"

Idents(reference) <- reference$seurat_clusters
avg_ref   <- AggregateExpression(reference, assays = "SCT", slot = "data", return.seurat = FALSE)$SCT
cl4_avg   <- avg_ref[, "g4"]


sce_data      <- GetAssayData(usc, slot = "scale.data")
common_genes  <- intersect(rownames(sce_data), names(cl4_avg))
sce_sub       <- sce_data[common_genes, ]
cl4_sub_prof  <- cl4_avg[common_genes]

corr_vals <- apply(sce_sub, 2, function(x) cor(x, cl4_sub_prof, method = "pearson"))
usc$cl4_correlation <- corr_vals

p_sce_corr <- FeaturePlot(
  usc,
  features = "cl4_correlation",
  order    = TRUE
) +
  scale_color_viridis_c(option = "plasma") +
  ggtitle("Correlation to Ref cluster 4") +
  theme_minimal(base_size = 16) +  
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5)
  )

print(p_sce_corr)

library(Seurat)
library(slingshot)
library(RColorBrewer)
library(ggplot2)
library(dplyr)
library(slingshot)
library(SingleCellExperiment)

DefaultAssay(usc) <- "SCT"
Idents(usc) <- usc$seurat_clusters
avg_TOP2A <- AggregateExpression(
  usc,
  features = "TOP2A",
  assays   = "SCT",
  slot     = "data",
  return.seurat = FALSE
)$SCT

rownames(avg_TOP2A) <- "TOP2A"

root_cluster <- names(which.max(avg_TOP2A["TOP2A", ]))
print(root_cluster)

sce_sce <- as.SingleCellExperiment(usc, assay = "SCT")
reducedDims(sce_sce)$UMAP <- Embeddings(usc, "umap")


sce_sce <- slingshot(
  sce_sce,
  clusterLabels = sce_sce$seurat_clusters,
  reducedDim    = "PCA",          
  start.clus    = root_cluster
)

library(Seurat)
library(slingshot)
library(SingleCellExperiment)
library(FNN)
library(ggplot2)
library(dplyr)
library(ggrepel)

pt_mat    <- slingPseudotime(sce_sce)
example_cl4 <- which(usc$cl4_like)[1]
end_clusts <- sapply(colnames(pt_mat), function(lin) {
  ord       <- slingCurves(sce_sce)[[lin]]$ord
  sce_sce$seurat_clusters[ ord[length(ord)] ]
})
names(end_clusts) <- colnames(pt_mat)


target_cluster   <- usc$seurat_clusters[ example_cl4 ]
chond_lineages   <- names(end_clusts)[ end_clusts == target_cluster ]

message("Chondrogenic lineages: ", paste(chond_lineages, collapse = ", "))


pca_coords  <- reducedDims(sce_sce)$PCA
umap_coords <- reducedDims(sce_sce)$UMAP


all_curves    <- slingCurves(sce_sce)
projected_df  <- bind_rows(
  lapply(names(all_curves), function(lin) {
    curve_pca <- all_curves[[lin]]$s
    nn    <- get.knnx(pca_coords, curve_pca, k = 1)$nn.index[,1]
    umap  <- umap_coords[nn, , drop=FALSE]
    df    <- as.data.frame(umap)
    colnames(df) <- c("UMAP_1","UMAP_2")
    df$Lineage <- lin
    df
  }),
  .id = NULL
)

cluster_colors <- c(
  "0"  = "#1f77b4",  
  "1"  = "#ff7f0e",  
  "2"  = "#2ca02c",  
  "3"  = "#d62728",  
  "4"  = "#9467bd",  
  "5"  = "#8c564b",
  "6"  = "#e377c2",
  "7"  = "#7f7f7f",
  "8"  = "#bcbd22",
  "9"  = "#17becf",
  "10" = "#aec7e8",
  "11" = "#ffbb78",
  "12" = "#98df8a",
  "13" = "#ff9896"
)


marker_only <- c(
  "0"  = "ALDH1A2", "1" = "H2BC14", "2" = "TIMP3", "3" = "TAGLN",
  "4"  = "CCNE2",   "5" = "TOP2A",  "6" = "CXCL14", "7" = "LEF1",
  "8"  = "BIRC5",   "9" = "CDH1",   "10" = "ACSM3", "11" = "MKI67",
  "12" = "PCAT1",   "13" = "AFF3"
)
go_summary <- c(
  "0"  = "Adhesion & Hypoxia", "1" = "Chromosome Segregation",
  "2"  = "Autophagy & Respiration", "3" = "Autophagy & Organelle",
  "4"  = "DNA Repair & Replication", "5" = "Chromosome Segregation",
  "6"  = "Hypoxia & Catabolism", "7" = "Autophagy & Lysosome",
  "8"  = "RNA Splicing", "9" = "Autophagy & Transport",
  "10" = "GTPase & ECM Assembly", "11" = "Ribosome & Splicing",
  "12" = "GTPase/TOR & Cilium", "13" = "Ribosome & Splicing"
)



library(dplyr)
library(ggplot2)
library(grid)   


legend_labels <- go_summary
legend_colors <- setNames(cluster_colors[names(marker_only)], legend_labels)


usc$marker           <- unname(marker_only[as.character(usc$seurat_clusters)])
usc$legend           <- unname(legend_labels[as.character(usc$seurat_clusters)])
usc$seurat_clusters  <- factor(usc$seurat_clusters)

wmat  <- slingCurveWeights(sce_sce)[, chond_lineages, drop=FALSE]
ptmat <- slingPseudotime(   sce_sce)[, chond_lineages, drop=FALSE]

usc$pseudo_chond_wt <- rowSums(wmat * ptmat, na.rm=TRUE) / rowSums(wmat, na.rm=TRUE)


n_valid_cells     <- colSums(!is.na(ptmat))
strongest_lineage <- names(which.max(n_valid_cells))


projected_strong <- projected_df %>% filter(Lineage == strongest_lineage)

umap_df <- Embeddings(usc, "umap") %>%
  as.data.frame() %>%
  mutate(pseudotime = usc$pseudo_chond_wt)


geom_other_curves <- geom_path(
  data      = projected_df %>% filter(Lineage != strongest_lineage),
  aes(x = UMAP_1, y = UMAP_2, group = Lineage),
  color     = "black",
  linewidth = 1
)
geom_strong_curve <- geom_path(
  data      = projected_strong,
  aes(x = UMAP_1, y = UMAP_2),
  color     = "black",
  linewidth = 1.5
)


p_branch1_labeled <- DimPlot(
  usc, reduction = "umap", group.by = "seurat_clusters", label = FALSE
) +
  scale_color_manual(values = cluster_colors) +
  ggtitle("Chondrogenic lineages") +
  theme_minimal(base_size = 16) +
  theme(
    plot.title     = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.text      = element_text(size = 14),
    axis.title     = element_text(size = 16),
    legend.position = "none"
  ) +
  geom_other_curves +
  geom_strong_curve +
  {
    centers1 <- Embeddings(usc, "umap") %>%
      as.data.frame() %>%
      mutate(cluster = usc$seurat_clusters) %>%
      group_by(cluster) %>%
      summarize(UMAP_1 = median(umap_1), UMAP_2 = median(umap_2), .groups = "drop")
    geom_label_repel(
      data = centers1,
      aes(x = UMAP_1, y = UMAP_2, label = cluster),
      fill = "white", color = "black", fontface = "bold", size = 8,
      box.padding = 0.5, point.padding = 0.3, segment.color = NA
    )
  } +
  guides(color = "none", fill = "none")


legend_labels <- go_summary[ names(cluster_colors) ]

p_branch2_labeled <- DimPlot(
  usc,
  reduction = "umap",
  group.by = "seurat_clusters",   
  label = FALSE
) +
  scale_color_manual(
    values = cluster_colors,
    breaks = names(cluster_colors),       
    labels = legend_labels               
  ) +
  guides(
    color = guide_legend(override.aes = list(size = 6, stroke = 0.5))
  ) +
  ggtitle("Differentiation trajectories") +
  theme_minimal(base_size = 16) +
  theme(
    plot.title   = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.text    = element_text(size = 14),
    axis.title   = element_text(size = 16),
    legend.title = element_blank(),
    legend.text  = element_text(size = 12)
  ) +
  geom_other_curves +
  geom_strong_curve +
  {
    centers2 <- Embeddings(usc, "umap") %>%
      as.data.frame() %>%
      mutate(
        cluster = as.character(usc$seurat_clusters),
        marker  = usc$marker
      ) %>%
      group_by(cluster, marker) %>%
      summarize(
        UMAP_1 = median(umap_1),
        UMAP_2 = median(umap_2),
        .groups = "drop"
      )
    geom_label_repel(
      data = centers2,
      aes(x = UMAP_1, y = UMAP_2, label = marker),
      fill         = "white",
      color        = "black",
      fontface     = "bold.italic",
      size         = 6,
      box.padding  = 0.4,
      point.padding= 0.3,
      segment.color= NA
    )
  }



p_branch3 <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = pseudotime)) +
  geom_point(size = 1) +
  scale_color_viridis_c(option = "plasma", name = "Pseudotime") +
  geom_other_curves +
  geom_strong_curve +
  ggtitle("Chondrogenic pseudotime") +
  theme_minimal(base_size = 16) +
  theme(
    plot.title   = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.text    = element_text(size = 14),
    axis.title   = element_text(size = 16),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text  = element_text(size = 12)
  )


umap_mat <- Embeddings(usc, "umap")
xr <- range(umap_mat[,1]); yr <- range(umap_mat[,2])
dx <- diff(xr)*0.10; dy <- diff(yr)*0.10

padx <- diff(xr) * 0.05
pady <- diff(yr) * 0.05

add_umap_axes <- function(plot) {
  plot +
    theme_void() +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    coord_cartesian(clip = "off") +
    annotate(
      "segment",
      x    = xr[1] - padx, 
      xend = xr[1] - padx + dx,
      y    = yr[1] - pady, 
      yend = yr[1] - pady,
      arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
      linewidth = 1
    ) +
    annotate(
      "segment",
      x    = xr[1] - padx,
      xend = xr[1] - padx,
      y    = yr[1] - pady, 
      yend = yr[1] - pady + dy,
      arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
      linewidth = 1
    ) +
    annotate(
      "text",
      x     = xr[1] - padx,
      y     = yr[1] - pady - 0.03 * diff(yr),
      label = "UMAP1",
      hjust = 0, vjust = 1,
      size  = 5
    ) +
    annotate(
      "text",
      x     = xr[1] - padx - 0.03 * diff(xr),
      y     = yr[1] - pady,
      label = "UMAP2",
      angle = 90,
      hjust = 0, vjust = 0,
      size  = 5
    ) +
    theme(
      plot.title     = element_text(size = 18, face = "bold", hjust = 0.5),
      legend.text    = element_text(size = 12),
      legend.title   = element_text(size = 14)
    )
}


p1_axes <- add_umap_axes(p_branch1_labeled) +
  scale_x_continuous(expand=expansion(mult=c(0.03,0))) +
  scale_y_continuous(expand=expansion(mult=c(0,0.03))) +
  theme(plot.margin=unit(c(1,1,1,1),"cm"))

p2_axes <- add_umap_axes(p_branch2_labeled) +
  scale_x_continuous(expand=expansion(mult=c(0.03,0))) +
  scale_y_continuous(expand=expansion(mult=c(0,0.03))) +
  theme(plot.margin=unit(c(1,1,1,1),"cm"))

p3_axes <- add_umap_axes(p_branch3) +
  scale_x_continuous(expand=expansion(mult=c(0.03,0))) +
  scale_y_continuous(expand=expansion(mult=c(0,0.03))) +
  theme(plot.margin=unit(c(1,1,1,1),"cm"))


p1_axes
p2_axes
p3_axes







p_violin <- VlnPlot(
  usc,
  features = "cl4_correlation",
  group.by = "seurat_clusters",
  pt.size = 0,
  sort = FALSE
) + 
  labs(
    title = "Correlation to chondrocytes",
    x = "Identity",
    y = "Correlation to chondrocytes"
  ) + 
  theme_minimal(base_size = 16) + 
  theme(
    panel.grid.major   = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.border        = element_blank(),
    axis.line           = element_line(color = "black", linewidth = 1),
    axis.ticks.y        = element_line(color = "black", linewidth = 1),
    axis.ticks.length   = unit(0.2, "cm"),
    plot.title          = element_text(size = 18, hjust = 0.5, face = "bold"),
    axis.text.x         = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y         = element_text(size = 14),
    axis.title.y        = element_text(size = 16, face = "bold"),
    legend.position     = "none"
  ) +
  scale_fill_manual(values = cluster_colors) +
  xlab(NULL) +
  ylab("Corrrelation")
print(p_violin)

library(Seurat)
library(dplyr)
library(ggplot2)
library(tidyverse)
library(patchwork)
library(viridis)

DefaultAssay(usc) <- "SCT"
Idents(usc) <- usc$seurat_clusters

genes <- c("SOX5", "SOX6", "SOX9")


avg_expr <- AverageExpression(usc, features = genes, assays = "SCT", slot = "data")$SCT

avg_expr_z <- t(scale(t(avg_expr)))

df_long <- as.data.frame(avg_expr_z) %>%
  rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "cluster", values_to = "z_expr")

df_long$cluster <- gsub("^g", "", df_long$cluster)
df_long$cluster <- factor(df_long$cluster, levels = sort(as.numeric(unique(df_long$cluster))))

p_sox_heat <- ggplot(df_long, aes(x = cluster, y = gene, fill = z_expr)) +
  geom_tile(color = "black") +
  scale_fill_gradient2(
    low = "#66A3FF", mid = "white", high = "#F66666",
    midpoint = 0, name = "Z-score"
  ) +
  labs(title = "SOX gene expression", x = NULL, y = NULL) +  
  theme_minimal(base_size = 16) +
  theme(
    axis.text.x  = element_text(size = 16, angle = 45, hjust = 1),
    axis.text.y  = element_text(size = 16, face = "bold.italic"),
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 12),
    plot.title   = element_text(size = 18, face = "bold", hjust = 0.5)
  )

print(p_sox_heat)
