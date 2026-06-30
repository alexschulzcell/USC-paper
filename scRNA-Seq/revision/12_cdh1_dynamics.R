# =========================================================
# Final R2 analysis: CDH1 and TOP2A dynamics
#
# Purpose: evaluate whether the CDH1-positive state behaves like a candidate
# transient aggregation-associated state along the qualitative pseudotime axis.
# The interpretation remains hypothesis-generating.
# =========================================================

source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))
source(file.path("scRNA-Seq", "revision", "00_revision_style_and_utils.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(viridis)
})

set.seed(1234)

in_obj  <- output_path("round2_objects", "integrated_USC_epithelial_reintegrated_pseudotime.rds")
out_dir <- output_path("round2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

genes <- c("CDH1", "TOP2A")

theme_pub <- function(base_size = 13) {
  theme_bw(base_size = base_size) +
    theme(panel.grid = element_blank(),
          plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5),
          axis.title = element_text(face = "bold"),
          legend.title = element_text(face = "bold"),
          legend.key = element_blank())
}
save_pub <- function(p, file, width = 7, height = 5) {
  ggsave(file.path(out_dir, file), plot = p, width = width, height = height,
         units = "in", device = cairo_pdf)
}
log_msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

# ---------------------------------------------------------
# 1. Load + assemble per-cell expression table
# ---------------------------------------------------------
log_msg("Loading re-integrated pseudotime object ...")
usc <- readRDS(in_obj)
DefaultAssay(usc) <- "RNA"
usc[["RNA"]] <- JoinLayers(usc[["RNA"]])

avail <- genes[genes %in% rownames(usc)]
if (length(avail) == 0) stop("Neither CDH1 nor TOP2A found in RNA assay.")
log_msg(sprintf("Genes available: %s", paste(avail, collapse = ", ")))

expr <- FetchData(usc, vars = avail)  # log-normalised expression
df <- data.frame(
  cell         = colnames(usc),
  pseudotime   = usc$pseudotime,
  new_cluster  = as.character(usc$seurat_clusters),
  orig_cluster = usc$orig_cluster,
  stage        = usc$stage,
  stringsAsFactors = FALSE
)
df <- cbind(df, expr[df$cell, , drop = FALSE])
df <- df[is.finite(df$pseudotime), ]
log_msg(sprintf("Cells with finite pseudotime: %d", nrow(df)))

# CDH1+ / TOP2A+ definition: detected (>0 normalised counts)
for (g in avail) df[[paste0(g, "_pos")]] <- df[[g]] > 0

# ---------------------------------------------------------
# 2. Pseudotime deciles -> rise-and-fall check
# ---------------------------------------------------------
df$pt_bin <- cut(df$pseudotime,
                 breaks = quantile(df$pseudotime, probs = seq(0, 1, 0.1), na.rm = TRUE),
                 include.lowest = TRUE, labels = FALSE)

bin_summary <- df %>%
  dplyr::group_by(pt_bin) %>%
  dplyr::summarise(
    n            = dplyr::n(),
    pt_mid       = median(pseudotime, na.rm = TRUE),
    CDH1_mean    = mean(CDH1, na.rm = TRUE),
    CDH1_pct_pos = 100 * mean(CDH1_pos, na.rm = TRUE),
    TOP2A_mean   = if ("TOP2A" %in% avail) mean(TOP2A, na.rm = TRUE) else NA_real_,
    TOP2A_pct_pos= if ("TOP2A" %in% avail) 100 * mean(TOP2A_pos, na.rm = TRUE) else NA_real_,
    .groups = "drop")
write.csv(bin_summary, file.path(out_dir, "cdh1_dynamics_by_pseudotime_decile.csv"),
          row.names = FALSE)

# Spearman CDH1 ~ pseudotime (monotone trend; weak -> non-monotone i.e. rise/fall plausible)
sp_cdh1 <- suppressWarnings(cor(df$CDH1, df$pseudotime, method = "spearman", use = "complete.obs"))
sp_top2a <- if ("TOP2A" %in% avail)
  suppressWarnings(cor(df$TOP2A, df$pseudotime, method = "spearman", use = "complete.obs")) else NA_real_

# Where is the peak decile, and is mean at the peak meaningfully above both ends?
peak_bin <- bin_summary$pt_bin[which.max(bin_summary$CDH1_mean)]
end_mean <- mean(bin_summary$CDH1_mean[bin_summary$pt_bin %in% c(min(bin_summary$pt_bin),
                                                                max(bin_summary$pt_bin))])
peak_mean <- max(bin_summary$CDH1_mean)

# ---------------------------------------------------------
# 3. Concentration check: distinct population vs. spread intermediate
#    Gini-like share: fraction of all CDH1+ cells living in the single
#    most-CDH1+ new cluster. High share -> distinct population.
# ---------------------------------------------------------
clus_cdh1 <- df %>%
  dplyr::group_by(new_cluster) %>%
  dplyr::summarise(n = dplyr::n(),
                   n_CDH1pos = sum(CDH1_pos),
                   CDH1_mean = mean(CDH1, na.rm = TRUE),
                   CDH1_pct_pos = 100 * mean(CDH1_pos, na.rm = TRUE),
                   median_pt = median(pseudotime, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::arrange(desc(CDH1_mean))
total_pos <- sum(df$CDH1_pos)
clus_cdh1$share_of_all_CDH1pos <- 100 * clus_cdh1$n_CDH1pos / total_pos
write.csv(clus_cdh1, file.path(out_dir, "cdh1_by_new_cluster.csv"), row.names = FALSE)
top_cluster_share <- max(clus_cdh1$share_of_all_CDH1pos)

# by original cluster (incl. old CDH1+ core = old cluster 7)
orig_cdh1 <- df %>%
  dplyr::group_by(orig_cluster) %>%
  dplyr::summarise(n = dplyr::n(),
                   CDH1_mean = mean(CDH1, na.rm = TRUE),
                   CDH1_pct_pos = 100 * mean(CDH1_pos, na.rm = TRUE),
                   median_pt = median(pseudotime, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::arrange(desc(CDH1_mean))
write.csv(orig_cdh1, file.path(out_dir, "cdh1_by_orig_cluster.csv"), row.names = FALSE)

# by stage
stage_cdh1 <- df %>%
  dplyr::group_by(stage) %>%
  dplyr::summarise(n = dplyr::n(),
                   CDH1_mean = mean(CDH1, na.rm = TRUE),
                   CDH1_pct_pos = 100 * mean(CDH1_pos, na.rm = TRUE),
                   TOP2A_mean = if ("TOP2A" %in% avail) mean(TOP2A, na.rm = TRUE) else NA_real_,
                   .groups = "drop")
write.csv(stage_cdh1, file.path(out_dir, "cdh1_by_stage.csv"), row.names = FALSE)

# ---------------------------------------------------------
# 4. Summary text
# ---------------------------------------------------------
writeLines(c(
  "CDH1 dynamics (re-integrated epithelial subset) - candidate analysis",
  "======================================================================",
  sprintf("Zellen (finite pseudotime): %d", nrow(df)),
  sprintf("CDH1+ Zellen gesamt: %d (%.1f%%)", total_pos, 100 * mean(df$CDH1_pos)),
  "",
  "--- Monotone Korrelation mit Pseudotime ---",
  sprintf("  Spearman CDH1  ~ pseudotime: %.3f", sp_cdh1),
  sprintf("  Spearman TOP2A ~ pseudotime: %.3f", sp_top2a),
  "  (schwache/negative Korrelation = nicht-monoton = rise-and-fall plausibel)",
  "",
  "--- Rise-and-fall-Check (CDH1 mean ueber Pseudotime-Dezile) ---",
  sprintf("  Peak-Dezil: %s (mean=%.3f)", peak_bin, peak_mean),
  sprintf("  Mittel der beiden End-Dezile: %.3f", end_mean),
  sprintf("  Peak/Enden-Ratio: %.2f", peak_mean / end_mean),
  "  (Ratio deutlich >1 und Peak in mittlerem Dezil = transientes Muster)",
  "",
  "--- Distinkte-Population-Check ---",
  sprintf("  Anteil aller CDH1+ Zellen im CDH1-reichsten neuen Cluster: %.1f%%", top_cluster_share),
  "  (hoher Anteil in EINEM Cluster = eher distinkte Population)",
  "",
  "--- Top neue Cluster nach CDH1 mean ---",
  paste(utils::capture.output(print(as.data.frame(head(clus_cdh1, 5)))), collapse = "\n"),
  "",
  "--- CDH1 nach Stage ---",
  paste(utils::capture.output(print(as.data.frame(stage_cdh1))), collapse = "\n")
), file.path(out_dir, "cdh1_dynamics_summary.txt"))

# ---------------------------------------------------------
# 5. Figures
# ---------------------------------------------------------
# (a) CDH1 (+ TOP2A) over pseudotime: per-cell points + loess
long <- df %>%
  dplyr::select(pseudotime, dplyr::all_of(avail)) %>%
  tidyr::pivot_longer(cols = dplyr::all_of(avail), names_to = "gene", values_to = "expr")
p_pt <- ggplot(long, aes(pseudotime, expr, colour = gene)) +
  geom_point(size = 0.3, alpha = 0.15) +
  geom_smooth(method = "loess", se = TRUE, span = 0.5, linewidth = 1.1) +
  scale_colour_manual(values = c(CDH1 = "#2166AC", TOP2A = "#B2182B")) +
  labs(title = "CDH1 and TOP2A expression across pseudotime",
       subtitle = sprintf("re-integrated epithelial subset | Spearman CDH1~PT = %.2f", sp_cdh1),
       x = "Pseudotime", y = "Normalised expression") +
  theme_pub()
save_pub(p_pt, "Fig_cdh1_top2a_over_pseudotime.pdf", width = 7.5, height = 5)

# (b) binned mean +/- %positive (CDH1) over deciles -> clean rise-and-fall view
bin_long <- bin_summary %>%
  dplyr::select(pt_mid, CDH1_mean, TOP2A_mean) %>%
  tidyr::pivot_longer(cols = c("CDH1_mean", "TOP2A_mean"),
                      names_to = "gene", values_to = "mean_expr") %>%
  dplyr::mutate(gene = sub("_mean", "", gene))
p_bin <- ggplot(bin_long, aes(pt_mid, mean_expr, colour = gene)) +
  geom_line(linewidth = 1.1) + geom_point(size = 2) +
  scale_colour_manual(values = c(CDH1 = "#2166AC", TOP2A = "#B2182B")) +
  labs(title = "Binned mean expression across pseudotime deciles",
       subtitle = "rise-and-fall of CDH1 would support a transient intermediate",
       x = "Pseudotime (decile median)", y = "Mean normalised expression") +
  theme_pub()
save_pub(p_bin, "Fig_cdh1_top2a_pseudotime_deciles.pdf", width = 7, height = 5)

# (c) CDH1 percent-positive across deciles
p_pct <- ggplot(bin_summary, aes(pt_mid, CDH1_pct_pos)) +
  geom_line(linewidth = 1.1, colour = "#2166AC") + geom_point(size = 2, colour = "#2166AC") +
  labs(title = "Percentage of CDH1+ cells across pseudotime deciles",
       x = "Pseudotime (decile median)", y = "% CDH1+ cells") +
  theme_pub()
save_pub(p_pct, "Fig_cdh1_percent_positive_deciles.pdf", width = 7, height = 5)

# (d) Violin CDH1 by new cluster (ordered by median pseudotime)
clus_order <- df %>% dplyr::group_by(new_cluster) %>%
  dplyr::summarise(m = median(pseudotime, na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(m) %>% dplyr::pull(new_cluster)
df$new_cluster <- factor(df$new_cluster, levels = clus_order)
p_vln_clus <- ggplot(df, aes(new_cluster, CDH1, fill = new_cluster)) +
  geom_violin(scale = "width", trim = TRUE) +
  labs(title = "CDH1 across new clusters (ordered by median pseudotime)",
       x = "New integrated cluster (early -> late)", y = "CDH1 expression") +
  theme_pub() + theme(legend.position = "none")
save_pub(p_vln_clus, "Fig_cdh1_by_new_cluster.pdf", width = 8, height = 5)

# (e) Violin CDH1 by stage
p_vln_stage <- ggplot(df, aes(stage, CDH1, fill = stage)) +
  geom_violin(scale = "width", trim = TRUE) +
  labs(title = "CDH1 by USC state", x = NULL, y = "CDH1 expression") +
  theme_pub() + theme(legend.position = "none",
                      axis.text.x = element_text(angle = 15, hjust = 1))
save_pub(p_vln_stage, "Fig_cdh1_by_stage.pdf", width = 6, height = 5)

# (f) FeaturePlots CDH1 + TOP2A on the new UMAP
p_feat <- FeaturePlot(usc, features = avail, order = TRUE, ncol = length(avail)) &
  scale_colour_viridis_c(option = "viridis")
save_pub(p_feat, "Fig_cdh1_top2a_featureplot.pdf", width = 5 * length(avail), height = 5)

log_msg(sprintf("DONE. Outputs in %s", out_dir))
log_msg(sprintf("Spearman CDH1~PT=%.3f | peak/ends ratio=%.2f | top-cluster CDH1+ share=%.1f%%",
                sp_cdh1, peak_mean / end_mean, top_cluster_share))
