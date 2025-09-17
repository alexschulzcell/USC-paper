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
  reducedDim    = "UMAP",
  start.clus    = root_cluster,
  omega = TRUE  
)

library(ggplot2)
library(FNN)
library(dplyr)


umap_coords <- reducedDims(sce_sce)$UMAP
pca_coords  <- reducedDims(sce_sce)$UMAP   

all_curves <- slingCurves(sce_sce)


projected_df <- bind_rows(
  lapply(names(all_curves), function(lin) {
    curve_coords <- all_curves[[lin]]$s   
    nn <- get.knnx(umap_coords, curve_coords, k=1)$nn.index[,1]
    umap <- umap_coords[nn, , drop=FALSE]
    df <- as.data.frame(umap)
    colnames(df) <- c("UMAP_1","UMAP_2")
    df$Lineage <- lin
    df
  }),
  .id = NULL
)


umap_df <- as.data.frame(umap_coords) %>%
  mutate(cl4_corr = usc$cl4_correlation)

ggplot(umap_df, aes(x=umap_1, y=umap_2, color=cl4_corr)) +
  geom_point(size=1) +
  scale_color_viridis_c(option="plasma") +
  geom_path(
    data = projected_df,
    aes(x=UMAP_1, y=UMAP_2, group=Lineage),
    color="black",
    alpha=0.7,
    linewidth=1
  ) +
  ggtitle("All Slingshot lineages over cl4 correlation") +
  theme_minimal(base_size=16)


library(ggplot2)
library(dplyr)

pt_mat <- slingPseudotime(sce_sce)


pseudo_all <- rowMeans(pt_mat, na.rm = TRUE)

pseudo_all <- 1 - pseudo_all

umap_df <- as.data.frame(reducedDims(sce_sce)$UMAP) %>%
  mutate(
    pseudotime = pseudo_all,
    cl4_corr   = usc$cl4_correlation
  )

all_curves <- slingCurves(sce_sce)
curve_df <- bind_rows(
  lapply(names(all_curves), function(lin) {
    df <- as.data.frame(all_curves[[lin]]$s)
    colnames(df) <- c("UMAP_1","UMAP_2")
    df$Lineage <- lin
    df
  })
)
ggplot(umap_df, aes(x = umap_1, y = umap_2, color = pseudotime)) +
  geom_point(size = 1) +
  scale_color_viridis_c(option = "plasma", na.value = "grey80") +
  geom_path(
    data = curve_df,
    aes(x = UMAP_1, y = UMAP_2, group = Lineage),
    color = "black",
    linewidth = 1
  ) +
  ggtitle("All Slingshot lineages (pseudotime flipped if needed)") +
  theme_minimal(base_size = 16)

library(Seurat)
library(slingshot)
library(SingleCellExperiment)
library(FNN)
library(ggplot2)
library(dplyr)
library(ggrepel)




pca_coords  <- reducedDims(sce_sce)$PCA
umap_coords <- reducedDims(sce_sce)$UMAP


all_curves <- slingCurves(sce_sce)
projected_df <- bind_rows(
  lapply(names(all_curves), function(lin) {
    curve_umap <- all_curves[[lin]]$s 
    df <- as.data.frame(curve_umap)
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
  "0"  = "ALDH1A2",  # progenitor / metabolic / retinoic-like 
  "1"  = "H2BC14",   # histone / chromosome segregation (cell cycle signature)
  "2"  = "TAGLN",    # contractile / cytoskeleton (smooth muscle / mesenchymal)
  "3"  = "TIMP3",    # ECM remodelling (chondro/ECM-related)
  "4"  = "PIF1",     # DNA repair / helicase signature (replication/repair)
  "5"  = "CCNE2",    # cell-cycle (G1/S regulator)
  "6"  = "SLC17A1",  # transporter / metabolic response
  "7"  = "LEF1",     # WNT / lineage regulator (developmental TF)
  "8"  = "ACSM3",    # metabolism / ECM interactions (cluster-specific)
  "9"  = "BIRC5",    # proliferation / mitotic signature (survivin)
  "10" = "CDH1",     # epithelial / adhesion 
  "11" = "TOP2A",    # mitotic / proliferation 
  "12" = "NPNT",     # ECM / adhesion (matches actin/adhesion GO)
  "13" = "AFF3"      # TF / transcriptional regulator 
)



go_summary <- c(
  "0"  = "Small GTPase signaling & Cell adhesion", 
  "1"  = "Chromosome segregation & DNA replication",
  "2"  = "Autophagy & Vacuole organization", 
  "3"  = "Respiration & ATP synthesis",
  "4"  = "Chromosome segregation & DNA repair",
  "5"  = "DNA replication & repair",
  "6"  = "Metabolism & Hypoxia response",
  "7"  = "Autophagy & Energy metabolism", 
  "8"  = "GTPase regulation & Cytoskeleton",
  "9"  = "RNA splicing & Nuclear transport",
  "10" = "Autophagy & Lysosome organization",
  "11" = "Ribosome biogenesis & RNA splicing",
  "12" = "Actin organization & Cell adhesion",
  "13" = "Ribosome biogenesis & RNA processing"
)


library(dplyr)
library(ggplot2)
library(grid)   


legend_labels <- go_summary
legend_colors <- setNames(cluster_colors[names(marker_only)], legend_labels)


usc$marker           <- unname(marker_only[as.character(usc$seurat_clusters)])
usc$legend           <- unname(legend_labels[as.character(usc$seurat_clusters)])
usc$seurat_clusters  <- factor(usc$seurat_clusters)

wmat  <- slingCurveWeights(sce_sce)
ptmat <- slingPseudotime(sce_sce)



geom_all_curves <- geom_path(
  data = projected_df,
  aes(x = UMAP_1, y = UMAP_2, group = Lineage),
  color = "black",
  linewidth = 2
)


p_branch1_labeled <- DimPlot(
  usc, reduction = "umap", group.by = "seurat_clusters", label = FALSE
) +
  scale_color_manual(values = cluster_colors) +
  ggtitle("All lineages (by clusters)") +
  theme_minimal(base_size = 16) +
  theme(
    plot.title     = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.text      = element_text(size = 14),
    axis.title     = element_text(size = 16),
    legend.position = "none"
  ) +
  geom_all_curves +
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
  }



legend_labels <- go_summary[ names(cluster_colors) ]

p_branch2_labeled <- DimPlot(
  usc, reduction = "umap", group.by = "seurat_clusters", label = FALSE
) +
  scale_color_manual(
    values = cluster_colors,
    breaks = names(cluster_colors),
    labels = go_summary[names(cluster_colors)]
  ) +
  guides(
    color = guide_legend(override.aes = list(size = 6, stroke = 0.5))
  ) +
  ggtitle("Differentiation trajectories (all lineages)") +
  theme_minimal(base_size = 16) +
  theme(
    plot.title   = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.text    = element_text(size = 14),
    axis.title   = element_text(size = 16),
    legend.title = element_blank(),
    legend.text  = element_text(size = 12)
  ) +
  geom_all_curves +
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
pseudo_all <- rowMeans(pt_mat, na.rm = TRUE)
usc$pseudo_all <- rowMeans(pt_mat, na.rm = TRUE)
pseudo <- usc$pseudo_all
pseudo_norm <- (pseudo - min(pseudo, na.rm=TRUE)) / 
  (max(pseudo, na.rm=TRUE) - min(pseudo, na.rm=TRUE))

pseudo_for_plot <- 1 - pseudo_norm    

usc$pseudo_plot <- pseudo_for_plot

umap_df <- Embeddings(usc, "umap") %>% as.data.frame() %>%
  mutate(pseudotime = usc$pseudo_plot)


p_branch3 <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = pseudotime)) +
  geom_point(size = 1) +
  scale_color_viridis_c(option = "plasma", name = "Pseudotime") +
  geom_all_curves +
  ggtitle("All pseudotime trajectories") +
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

