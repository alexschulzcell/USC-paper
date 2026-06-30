# ============================================================================
# Final R2 analysis: probabilistic cartilage-atlas mapping summary.
#
# Purpose: summarise cartilage reference mapping by prediction-score
# distributions and confidence thresholds rather than treating best-label
# transfer as identity. This script reads pipeline-generated CSV tables only.
# ============================================================================

source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))

suppressWarnings(suppressMessages({
  library(ggplot2)
}))

tabdir <- output_path("integrated")
refdir <- output_path("reference")
outdir <- output_path("round2")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

meta <- read.csv(file.path(tabdir, "integrated_USC_metadata_with_mapping.csv"),
                 stringsAsFactors = FALSE, check.names = FALSE)
ref  <- read.csv(file.path(refdir, "reference_cluster_subtype_scores.csv"),
                 stringsAsFactors = FALSE, check.names = FALSE)

stopifnot(all(c("PredictedRefCluster","PredictionScore","stage","integrated_snn_res.0.6") %in% colnames(meta)))
meta$cluster <- meta$`integrated_snn_res.0.6`
meta$PredictedRefCluster <- as.character(meta$PredictedRefCluster)
meta <- meta[!is.na(meta$PredictionScore), ]

n_total <- nrow(meta)
cat("Total cells with mapping:", n_total, "\n")

# ---------------------------------------------------------------------------
# 1. Label reference-atlas clusters by argmax subtype signature score
# ---------------------------------------------------------------------------
score_cols <- setdiff(colnames(ref), "cluster")
ref$argmax_subtype <- score_cols[apply(ref[, score_cols], 1, which.max)]
ref$argmax_value   <- apply(ref[, score_cols], 1, max)

# human-readable + a coarse "mature-cartilage identity" grouping
# strong/clear cartilage identity: Mature_Chondrocyte (8), Homeostatic_Articular (3,4),
# Hypertrophic (9), Fibrochondrocyte (7). Weak/none: argmax < 0.30 or all-negative.
ref$ref_label <- ref$argmax_subtype
ref$cartilage_identity <- ifelse(ref$argmax_value >= 0.5, "clear",
                          ifelse(ref$argmax_value >= 0.25, "weak", "ambiguous/none"))
# mature-chondrocyte-leaning reference clusters (the reviewer's "mature chondrocytes"):
mature_like_refs <- ref$cluster[ref$argmax_subtype %in%
                       c("Mature_Chondrocyte_score1","Homeostatic_Articular_score1") &
                       ref$cartilage_identity != "ambiguous/none"]
mature_like_refs <- as.character(mature_like_refs)
cat("Reference clusters labelled mature-/articular-chondrocyte-like:",
    paste(mature_like_refs, collapse = ", "), "\n")

write.csv(ref, file.path(outdir, "atlas_reference_cluster_identity.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 2. Prediction-score distribution (overall, by stage, by cluster)
# ---------------------------------------------------------------------------
qs <- c(0.1,0.25,0.5,0.75,0.9)
overall_q <- quantile(meta$PredictionScore, qs)
cat("\nOverall PredictionScore quantiles:\n"); print(round(overall_q,3))

thresholds <- c(0.4, 0.5, 0.6)
frac_ge <- sapply(thresholds, function(t) mean(meta$PredictionScore >= t))
names(frac_ge) <- paste0("frac_ge_", thresholds)
cat("\nOverall fraction of cells with PredictionScore >= threshold:\n")
print(round(frac_ge,3))

summ_stat <- function(x) c(n = length(x),
                           median = median(x),
                           q25 = quantile(x,0.25), q75 = quantile(x,0.75),
                           frac_ge_0.4 = mean(x>=0.4),
                           frac_ge_0.5 = mean(x>=0.5),
                           frac_ge_0.6 = mean(x>=0.6))

by_stage <- do.call(rbind, by(meta$PredictionScore, meta$stage, summ_stat))
by_stage <- data.frame(stage = rownames(by_stage), by_stage, row.names = NULL, check.names = FALSE)
write.csv(by_stage, file.path(outdir, "atlas_mapping_score_by_stage.csv"), row.names = FALSE)
cat("\nPredictionScore by stage:\n"); print(round(as.matrix(by_stage[,-1]),3))

by_cluster <- do.call(rbind, by(meta$PredictionScore, meta$cluster, summ_stat))
by_cluster <- data.frame(cluster = rownames(by_cluster), by_cluster, row.names = NULL, check.names = FALSE)
by_cluster <- by_cluster[order(as.numeric(by_cluster$cluster)), ]
write.csv(by_cluster, file.path(outdir, "atlas_mapping_score_by_cluster.csv"), row.names = FALSE)
cat("\nPredictionScore by integrated cluster:\n"); print(round(as.matrix(by_cluster[,-1]),3))

# ---------------------------------------------------------------------------
# 3. Where do cells map, and at what confidence? mature-like vs other
# ---------------------------------------------------------------------------
meta$maps_mature_like <- meta$PredictedRefCluster %in% mature_like_refs
thr <- 0.5  # primary confidence threshold

tab_overall <- data.frame(
  group = c("all cells", "chUSC", "uUSC"),
  n = c(n_total, sum(meta$stage=="Chondrogenically differentiated USC"),
        sum(meta$stage=="Undifferentiated USC")),
  frac_maps_mature_like = c(
    mean(meta$maps_mature_like),
    mean(meta$maps_mature_like[meta$stage=="Chondrogenically differentiated USC"]),
    mean(meta$maps_mature_like[meta$stage=="Undifferentiated USC"])),
  frac_mature_like_AND_conf = c(
    mean(meta$maps_mature_like & meta$PredictionScore>=thr),
    mean((meta$maps_mature_like & meta$PredictionScore>=thr)[meta$stage=="Chondrogenically differentiated USC"]),
    mean((meta$maps_mature_like & meta$PredictionScore>=thr)[meta$stage=="Undifferentiated USC"]))
)
write.csv(tab_overall, file.path(outdir, "atlas_mapping_mature_like_summary.csv"), row.names = FALSE)
cat("\nMature-like mapping (threshold", thr, "):\n"); print(tab_overall)

# fraction of each integrated cluster that confidently maps to mature-like refs
conf_by_cluster <- do.call(rbind, by(meta, meta$cluster, function(d) {
  data.frame(cluster = d$cluster[1],
             n = nrow(d),
             frac_conf_ge_0.5 = mean(d$PredictionScore>=0.5),
             frac_mature_like = mean(d$maps_mature_like),
             frac_mature_like_conf = mean(d$maps_mature_like & d$PredictionScore>=0.5),
             median_score = median(d$PredictionScore))
}))
conf_by_cluster <- conf_by_cluster[order(as.numeric(conf_by_cluster$cluster)), ]
write.csv(conf_by_cluster, file.path(outdir, "atlas_mapping_confident_mature_by_cluster.csv"), row.names = FALSE)
cat("\nConfident mature-like mapping by cluster:\n"); print(conf_by_cluster, row.names = FALSE)

# ---------------------------------------------------------------------------
# 4. Figures
# ---------------------------------------------------------------------------
# (a) overall/stage summary: confident mature-/articular-like mapping
summary_plot <- tab_overall
summary_plot$group <- factor(summary_plot$group, levels = c("all cells", "uUSC", "chUSC"))
summary_plot <- summary_plot[order(summary_plot$group), ]
summary_plot$group_label <- factor(c("All cells", "uUSC", "chUSC"), levels = c("All cells", "uUSC", "chUSC"))
summary_plot$percent_mature_like_conf <- 100 * summary_plot$frac_mature_like_AND_conf

p0 <- ggplot(summary_plot, aes(group_label, percent_mature_like_conf, fill = group)) +
  geom_col(width = 0.65, colour = "grey30", linewidth = 0.3) +
  geom_text(
    aes(label = sprintf("%.1f%%", percent_mature_like_conf)),
    vjust = -0.35,
    size = 3
  ) +
  scale_fill_manual(values = c("all cells" = "grey60", "uUSC" = "#0072B2", "chUSC" = "#D55E00")) +
  ylim(0, max(summary_plot$percent_mature_like_conf) * 1.25 + 1) +
  labs(
    x = NULL,
    y = "% of cells",
    title = "Confident similarity to mature/articular cartilage",
    subtitle = "prediction score >= 0.5",
    fill = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")

ggsave(file.path(outdir, "Fig_atlas_mapping_mature_like_summary.pdf"), p0, width = 4.8, height = 4.2)

# (a) ECDF of prediction scores by stage with threshold lines
p1 <- ggplot(meta, aes(PredictionScore, colour = stage)) +
  stat_ecdf(linewidth = 0.9) +
  geom_vline(xintercept = thresholds, linetype = "dashed", colour = "grey50") +
  annotate("text", x = thresholds, y = 0.02, label = thresholds, size = 3, colour = "grey30") +
  labs(x = "Atlas label-transfer prediction score",
       y = "Cumulative fraction of cells",
       title = "Distribution of atlas mapping confidence (n=1)",
       colour = "Stage") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(outdir, "Fig_atlas_mapping_score_ecdf.pdf"), p1, width = 6, height = 4.5)

# (b) per-cluster: fraction confidently mapping to mature-like refs
cb <- conf_by_cluster
cb$cluster <- factor(cb$cluster, levels = cb$cluster[order(as.numeric(cb$cluster))])
p2 <- ggplot(cb, aes(cluster, frac_mature_like_conf)) +
  geom_col(fill = "#3B6FB6") +
  geom_text(aes(label = sprintf("%.2f", frac_mature_like_conf)), vjust = -0.3, size = 2.6) +
  ylim(0, max(cb$frac_mature_like_conf)*1.15 + 0.01) +
  labs(x = "Integrated cluster",
       y = "Fraction of cells: mature/articular ref  &  score >= 0.5",
       title = "Confident mapping to mature-chondrocyte-like atlas states") +
  theme_bw(base_size = 11)
ggsave(file.path(outdir, "Fig_atlas_mapping_mature_like_by_cluster.pdf"), p2, width = 7, height = 4.2)

cat("\nDONE. Outputs written to: ", outdir, "\n", sep = "")
