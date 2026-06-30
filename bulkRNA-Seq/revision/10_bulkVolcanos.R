source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
  library(readxl)
})

create_volcano_plot <- function(file_path, condition_label, marker_genes, colors, title_text = NULL) {
  
  deg_table <- read_xlsx(file_path)
  
  deg_table_clean <- deg_table %>%
    filter(!is.na(log2FoldChange), !is.na(padj)) %>%
    mutate(
      padj = ifelse(padj == 0, .Machine$double.xmin, padj)
    )
  
  pval_threshold <- 0.05
  logfc_threshold <- 1
  
  y_max_data <- max(-log10(deg_table_clean$padj), na.rm = TRUE)
  y_cap <- ceiling(y_max_data / 10) * 10
  
  message("Max -log10(padj): ", round(y_max_data, 1), " -> y-axis cap set to: ", y_cap)
  
  deg_table_clean <- deg_table_clean %>%
    mutate(
      Direction = case_when(
        padj < pval_threshold & log2FoldChange > logfc_threshold  ~ paste0(condition_label, " up"),
        padj < pval_threshold & log2FoldChange < -logfc_threshold ~ paste0(condition_label, " down"),
        TRUE ~ "Not significant"
      ),
      Color = Direction,
      Marker = ifelse(gene_symbol %in% marker_genes, gene_symbol, NA),
      y_raw  = -log10(padj),
      y_plot = ifelse(y_raw > y_cap, y_cap, y_raw),
      is_capped = y_raw > y_cap
    )
  
  filtered_deg_table <- deg_table_clean %>%
    filter(between(log2FoldChange, -10, 10))
  
  normal_points <- filtered_deg_table %>% filter(!is_capped)
  capped_points <- filtered_deg_table %>% filter(is_capped)
  marker_points <- filtered_deg_table %>% filter(!is.na(Marker))
  
  volcano_plot <- ggplot(filtered_deg_table, aes(x = log2FoldChange, y = y_plot, color = Color)) +
    geom_point(data = normal_points, alpha = 0.85, size = 3) +
    geom_point(data = capped_points, alpha = 0.85, size = 3, shape = 17) +
    scale_color_manual(values = colors) +
    geom_vline(xintercept = c(-logfc_threshold, logfc_threshold), linetype = "dotted", color = "grey40", linewidth = 0.6) +
    geom_hline(yintercept = -log10(pval_threshold), linetype = "dotted", color = "grey40", linewidth = 0.6) +
    geom_point(data = marker_points, aes(y = y_plot), size = 4.2, color = "black", shape = 21, fill = "white", stroke = 1.2) +
    geom_label_repel(
      data = marker_points,
      aes(label = Marker, y = y_plot),
      color = "black",
      size = 6,
      fill = "white",
      fontface = "bold.italic",
      box.padding = 0.5,
      point.padding = 0.4,
      max.overlaps = Inf,
      min.segment.length = 0
    ) +
    scale_y_continuous(
      limits = c(0, y_cap),
      breaks = scales::pretty_breaks(n = 6),
      labels = function(x) ifelse(x == y_cap, paste0(">=", y_cap), x),
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(
      title = title_text,
      x = expression(log[2]~"Fold Change"),
      y = expression(-log[10]~"(p-adj.)"),
      color = NULL
    ) +
    theme_classic(base_size = 16) +
    theme(
      legend.position = "none",
      plot.title  = element_text(size = 18, face = "bold", hjust = 0.5),
      axis.title  = element_text(size = 16, face = "bold"),
      axis.text   = element_text(size = 14),
      axis.line   = element_line(linewidth = 0.8),
      panel.grid  = element_blank()
    )
  
  volcano_plot
}

osteo_path <- require_input(input_paths$bulk_osteo_deg, "input_paths$bulk_osteo_deg")
chondro_path <- require_input(input_paths$bulk_chondro_deg, "input_paths$bulk_chondro_deg")
dir.create(output_path("bulk"), recursive = TRUE, showWarnings = FALSE)

osteo_markers <- c("RUNX2", "SP7", "ALPL", "BGLAP", "SPP1")
osteo_colors <- c(
  "osteoUSC up" = "#F66666",
  "osteoUSC down" = "firebrick4",
  "Not significant" = "grey80"
)

volcano_osteo <- create_volcano_plot(
  file_path = osteo_path,
  condition_label = "osteoUSC",
  marker_genes = osteo_markers,
  colors = osteo_colors,
  title_text = "osteoUSC vs. USC"
)

print(volcano_osteo)
ggsave(output_path("bulk", "Fig_bulk_volcano_osteoUSC_vs_USC.pdf"),
       volcano_osteo, width = 7, height = 5, units = "in", device = cairo_pdf)

chondro_markers <- c("SOX9", "SOX5", "SOX6", "COL2A1", "COMP", "MATN3", "CILP", "PRG4")
chondro_colors <- c(
  "chondroUSC up" = "#66A3FF",
  "chondroUSC down" = "navy",
  "Not significant" = "grey80"
)

volcano_chondro <- create_volcano_plot(
  file_path = chondro_path,
  condition_label = "chondroUSC",
  marker_genes = chondro_markers,
  colors = chondro_colors,
  title_text = "chondroUSC vs. USC"
)

print(volcano_chondro)
ggsave(output_path("bulk", "Fig_bulk_volcano_chondroUSC_vs_USC.pdf"),
       volcano_chondro, width = 7, height = 5, units = "in", device = cairo_pdf)
