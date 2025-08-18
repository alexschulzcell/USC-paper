library(Seurat)
library(dplyr)
library(ggplot2)

sce <- readRDS("AS_U_scRNA_seurat_thresholded.rds")


markers <- FindAllMarkers(
  object   = sce,
  only.pos = TRUE,
  min.pct  = 0.25
)

top20_per_cluster <- markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 20)


top_bio_markers <- c(
  "ALPK2",  # cluster 0
  "H2BC14",  # cluster 1
  "PIF1",  # cluster 2 
  "E2F1",   # cluster 3
  "SLC22A2",# cluster 4
  "CSKMT",  # cluster 5
  "TOP2A",  # cluster 6
  "CDH1",   # cluster 7
  "NR1D1"   # cluster 8
)

top_bio_markers <- unique(top_bio_markers)

dp_bio <- DotPlot(sce, features = top_bio_markers)$data

ggplot(dp_bio, aes(x = id, y = features.plot)) +
  geom_point(
    aes(size = pct.exp, fill = avg.exp.scaled),
    shape  = 21,      
    color  = "black", 
    stroke = 0.3       
  ) +
  scale_fill_gradientn(
    colors = c("#66A3FF", "white", "#F66666"),
    name   = "Expression"
  ) +
  scale_size(range = c(1, 8)) +
  labs(
    title = "Cluster markers",
    x     = NULL,
    y     = NULL,
    fill  = "Expression",
    size  = "Pct. Expressing"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title        = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.text.x       = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y       = element_text(size = 14, face = "italic"),
    legend.title      = element_text(size = 14),
    legend.text       = element_text(size = 12),
    panel.grid.major  = element_line(color = "grey90")
  )



pec_markers <- c(
  "PAX2","PAX8",
  "CLDN1","CLDN2","CLDN16",
  "ANXA3","AKAP12",
  "WT1","UCHL1",
  "PROM1","CD24",
  "CD44","TAGLN","VIM"
)




dp_data <- DotPlot(sce, features = pec_markers)$data

ggplot(dp_data, aes(x = id, y = features.plot)) +
  geom_point(
    aes(size = pct.exp, fill = avg.exp.scaled),
    shape  = 21,
    color  = "black",
    stroke = 0.3
  ) +
  scale_fill_gradientn(
    colors = c("#66A3FF", "white", "#F66666"),
    name   = "Expression"
  ) +
  scale_size(range = c(1, 8)) +
  labs(
    title    = "PEC markers",
    x        = NULL,
    y        = NULL,
    fill     = "Expression",
    size     = "Pct. Expressing"
  ) +
  theme_minimal(base_size = 14) + 
  theme(
    plot.title        = element_text(size  = 18, face = "bold", hjust = 0.5),       
    axis.text.x       = element_text(size  = 14, angle = 45, hjust = 1), 
    axis.text.y       = element_text(size  = 14, face = "italic"),     
    legend.title      = element_text(size  = 14),
    legend.text       = element_text(size  = 12),
    panel.grid.major  = element_line(color = "grey90")
  )


sce$top_bio_marker <- plyr::mapvalues(
  x    = as.character(Idents(sce)),
  from = as.character(sort(unique(Idents(sce)))),
  to   = top_bio_markers
)


DimPlot(
  sce,
  group.by   = "top_bio_marker",
  label      = TRUE,
  repel      = TRUE,
  label.size = 5.5
) + 
  ggtitle("USC UMAP (Marker Genes)") +
  theme(
    legend.text  = element_text(size = 13),
    legend.title = element_text(size = 13, face = "bold")
  )


library(Seurat)
library(ggplot2)
library(ggrepel)

my_marker_cols <- c(
  ALPK2  = "#e41a1c",
  H2BC14 = "#377eb8",
  PIF1   = "#4daf4a",
  E2F1   = "#984ea3",
  SLC22A2= "#FF7F00",
  CSKMT  = "#FFFF33",
  TOP2A  = "#A65628",
  CDH1   = "#F781BF",
  NR1D1  = "#999999"
)



p <- DimPlot(
  sce,
  group.by = "top_bio_marker",
  label    = FALSE,
  repel    = FALSE
) +
  scale_color_manual(values = my_marker_cols) +
  theme_void() +
  theme(
    legend.position = "none", 
    plot.title      = element_text(size = 18, face = "bold", hjust = 0.5)
  )

umap_mat <- Embeddings(sce, "umap")
xr <- range(umap_mat[,1])
yr <- range(umap_mat[,2])


dx <- diff(xr) * 0.20
dy <- diff(yr) * 0.20

centroids <- FetchData(sce, vars = c("umap_1","umap_2","top_bio_marker")) %>%
  as.data.frame() %>%
  group_by(top_bio_marker) %>%
  summarize(UMAP1 = mean(umap_1), UMAP2 = mean(umap_2))


centroids <- centroids %>%
  mutate(
    UMAP1 = ifelse(top_bio_marker == "TOP2A", UMAP1 + 1.5, UMAP1),
    UMAP2 = ifelse(top_bio_marker == "TOP2A", UMAP2 + 0.5, UMAP2)
  )


p +
  geom_segment(
    data        = data.frame(),
    aes(x = xr[1], y = yr[1], xend = xr[1] + dx, yend = yr[1]),
    arrow       = arrow(length = unit(0.2, "cm"), type = "closed"),
    linewidth   = 1,
    inherit.aes = FALSE
  ) +
  geom_segment(
    data        = data.frame(),
    aes(x = xr[1], y = yr[1], xend = xr[1], yend = yr[1] + dy),
    arrow       = arrow(length = unit(0.2, "cm"), type = "closed"),
    linewidth   = 1,
    inherit.aes = FALSE
  ) +
  annotate(
    "text",
    x      = xr[1],
    y      = yr[1] - 0.02 * diff(yr),
    label  = "UMAP1",
    hjust  = 0,
    vjust  = 1,
    size   = 5
  ) +
  annotate(
    "text",
    x      = xr[1] - 0.02 * diff(xr),
    y      = yr[1],
    label  = "UMAP2",
    hjust  = 0,
    vjust  = 0,
    angle  = 90,
    size   = 5
  ) +
  geom_label_repel(
    data        = centroids,
    aes(x = UMAP1, y = UMAP2, label = top_bio_marker),
    fontface    = "bold.italic",
    size        = 6,
    fill        = "white",         
    color       = "black",         
    box.padding = 0.3,
    point.padding = 0.3,
    label.size  = 0.3,             
    label.r     = unit(0.1, "lines"),  
    inherit.aes = FALSE
  ) +
  ggtitle("USC marker genes")
    
