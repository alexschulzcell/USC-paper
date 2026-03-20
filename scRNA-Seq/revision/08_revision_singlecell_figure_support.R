source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))
source(file.path("scRNA-Seq", "revision", "00_revision_style_and_utils.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(tidyr)
  library(pheatmap)
  library(stringr)
  library(scales)
  library(viridis)
  library(ggrepel)
})

uusc <- readRDS(output_path("uUSC_annotation", "uUSC_revision_annotated.rds"))
chusc <- readRDS(output_path("chUSC", "chUSC_revision_seurat.rds"))
usc_int <- readRDS(output_path("integrated", "integrated_USC_revision_mapped.rds"))
usc <- readRDS(output_path("pseudotime", "integrated_USC_revision_pseudotime.rds"))
reference <- readRDS(output_path("reference", "reference_cartilage_revision.rds"))

DefaultAssay(uusc) <- "RNA"
DefaultAssay(chusc) <- "RNA"
DefaultAssay(usc_int) <- "integrated"
DefaultAssay(usc) <- "RNA"
DefaultAssay(reference) <- "integrated"

Idents(uusc) <- uusc$seurat_clusters
Idents(chusc) <- chusc$seurat_clusters
Idents(usc_int) <- usc_int$seurat_clusters
Idents(usc) <- usc$seurat_clusters
Idents(reference) <- reference$seurat_clusters

theme_science <- function() {
  theme_minimal(base_size = 13, base_family = "Arial") %+replace%
    theme(
      axis.line = element_line(colour = "black", linewidth = 0.4),
      axis.ticks = element_line(colour = "black", linewidth = 0.3),
      axis.title = element_text(size = 12, face = "plain"),
      axis.text = element_text(size = 10, colour = "black"),
      panel.grid = element_blank(),
      panel.border = element_blank(),
      panel.background = element_blank(),
      plot.background = element_blank(),
      plot.title = element_text(size = 13, face = "bold", hjust = 0, margin = margin(b = 4)),
      plot.subtitle = element_text(size = 10, hjust = 0, colour = "grey30"),
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9),
      legend.key.size = unit(0.35, "cm"),
      legend.background = element_blank(),
      strip.text = element_text(size = 11, face = "bold"),
      strip.background = element_blank(),
      plot.margin = margin(8, 8, 8, 8)
    )
}

stage_cols <- c("uUSCs" = "#4E79A7", "chUSCs" = "#E15759")

usc_int$stage_short <- dplyr::recode(
  usc_int$stage,
  "Undifferentiated USC" = "uUSCs",
  "Chondrogenically differentiated USC" = "chUSCs"
)

refstate_cols <- c(
  "Articular cartilage" = "#59A14F",
  "Mature cartilage" = "#4E79A7",
  "Hypertrophic cartilage" = "#E15759",
  "Fibrocartilage" = "#EDC948"
)

make_dimplot <- function(obj, group.by = NULL, label = FALSE, repel = TRUE,
                         title = NULL, subtitle = NULL,
                         label_size = 5, show_legend = FALSE, cols = NULL) {
  p <- DimPlot(
    obj,
    group.by = group.by,
    label = label,
    repel = repel,
    label.size = label_size,
    cols = cols,
    pt.size = 0.3
  ) +
    labs(title = title, subtitle = subtitle, x = "UMAP 1", y = "UMAP 2") +
    theme_science()
  
  if (!show_legend) p <- p + theme(legend.position = "none")
  p
}

make_feature_panel <- function(obj, features, titles = NULL, ncol = 2, pt.size = 0.25, order = TRUE) {
  plot_list <- lapply(seq_along(features), function(i) {
    feat <- features[i]
    ttl <- if (is.null(titles)) feat else titles[i]
    FeaturePlot(obj, features = feat, order = order, pt.size = pt.size) &
      scale_color_viridis_c(option = "magma", na.value = "grey90") &
      labs(title = ttl, x = "UMAP 1", y = "UMAP 2") &
      theme_science()
  })
  wrap_plots(plot_list, ncol = ncol)
}

make_dotplot <- function(obj, features, title = NULL, subtitle = NULL) {
  DotPlot(obj, features = features) +
    scale_color_viridis_c(option = "magma", name = "Avg. Expr.") +
    RotatedAxis() +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme_science() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "italic"))
}

# keep as figure-support / console-print script
# no fixed working directory and no personal file paths remain