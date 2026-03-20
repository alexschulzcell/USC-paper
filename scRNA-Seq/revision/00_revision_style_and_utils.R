suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(ggrepel)
  library(viridis)
})

if (!exists("output_dir")) {
  stop("Please source 00_revision_config.R before 00_revision_style_and_utils.R", call. = FALSE)
}

base_size_global <- 13

theme_pub <- function(base_size = base_size_global) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      axis.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey95", colour = "black"),
      strip.text = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      legend.key = element_blank()
    )
}

save_pub <- function(plot, filename, width = 7, height = 5) {
  full_path <- file.path(output_dir, filename)
  dir.create(dirname(full_path), recursive = TRUE, showWarnings = FALSE)
  ggsave(full_path, plot = plot, width = width, height = height, units = "in", device = cairo_pdf)
}

safe_dir_create <- function(path) {
  full_path <- file.path(output_dir, path)
  if (!dir.exists(full_path)) dir.create(full_path, recursive = TRUE)
}

clean_gene_symbols <- function(x) make.unique(x)

median_by_cluster <- function(seu, vars, cluster_col = "seurat_clusters") {
  meta_df <- seu@meta.data
  clusters <- meta_df[[cluster_col]]
  
  out_list <- lapply(vars, function(v) {
    tapply(meta_df[[v]], clusters, median, na.rm = TRUE)
  })
  
  names(out_list) <- vars
  out_df <- as.data.frame(out_list, check.names = FALSE)
  out_df$cluster <- rownames(out_df)
  rownames(out_df) <- NULL
  
  out_df <- out_df[, c("cluster", names(out_list)), drop = FALSE]
  out_df
}

panel_score_names <- function(prefixes) paste0(prefixes, "_score1")