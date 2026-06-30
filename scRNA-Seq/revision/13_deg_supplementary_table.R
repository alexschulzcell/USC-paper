# ============================================================================
# Final R2 analysis: cluster annotation and complete DEG supplementary table.
#
# Purpose: build the final supplementary workbook linking explicit cluster
# annotation, marker-panel definitions, and full differential-expression lists.
# This script reads pipeline-generated CSV tables only; it does not recompute
# Seurat objects.
# ============================================================================

source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))

suppressPackageStartupMessages(library(openxlsx))

## ---- Paths -----------------------------------------------------------------
tab_dir   <- output_dir
out_dir   <- output_path("round2")
out_xlsx  <- file.path(out_dir, "Additional_file_USC_cluster_annotation_and_DEGs.xlsx")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_csv0 <- function(p) read.csv(p, stringsAsFactors = FALSE, check.names = FALSE)

## ---- Load reproduced marker tables (full DEG lists) ------------------------
deg_int  <- read_csv0(file.path(tab_dir, "marker_checks", "integrated_cluster_markers_all.csv"))
deg_uusc <- read_csv0(file.path(tab_dir, "uUSC",  "uUSC_markers_all_clusters.csv"))
deg_chusc<- read_csv0(file.path(tab_dir, "chUSC", "chUSC_markers_all_clusters.csv"))

# Order columns consistently and sort by cluster then effect size.
tidy_deg <- function(d) {
  d$cluster <- as.character(d$cluster)
  keep <- c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val", "p_val_adj")
  d <- d[, keep]
  d <- d[order(suppressWarnings(as.integer(d$cluster)),
              -d$avg_log2FC, d$p_val_adj), ]
  rownames(d) <- NULL
  d
}
deg_int  <- tidy_deg(deg_int)
deg_uusc <- tidy_deg(deg_uusc)
deg_chusc<- tidy_deg(deg_chusc)

## ---- Per-cluster cell counts + dominant stage (from integrated metadata) ---
meta <- read_csv0(file.path(tab_dir, "integrated", "integrated_USC_metadata_with_mapping.csv"))
meta$seurat_clusters <- as.character(meta$seurat_clusters)

stage_short <- function(x) ifelse(grepl("^Undiff", x), "uUSC",
                           ifelse(grepl("^Chondro", x), "chUSC", x))

int_counts <- aggregate(list(n = rep(1, nrow(meta))),
                        by = list(cluster = meta$seurat_clusters), FUN = sum)
# dominant stage per integrated cluster
dom_stage <- sapply(int_counts$cluster, function(cl) {
  tt <- table(stage_short(meta$stage[meta$seurat_clusters == cl]))
  paste0(names(which.max(tt)), " (",
         round(100 * max(tt) / sum(tt)), "%)")
})
int_counts$dominant_stage <- dom_stage

# uUSC / chUSC per-cluster cell counts from their stage subset in the metadata
uusc_counts <- {
  m <- meta[stage_short(meta$stage) == "uUSC" & !is.na(meta$uusc_cluster), ]
  as.data.frame(table(cluster = as.character(m$uusc_cluster)),
                stringsAsFactors = FALSE, responseName = "n_cells")
}
chusc_counts <- {
  m <- meta[stage_short(meta$stage) == "chUSC" & !is.na(meta$chusc_cluster), ]
  as.data.frame(table(cluster = as.character(m$chusc_cluster)),
                stringsAsFactors = FALSE, responseName = "n_cells")
}

## ---- Helper: top markers string per cluster --------------------------------
top_markers <- function(deg, cl, n = 8) {
  sub <- deg[deg$cluster == cl & deg$p_val_adj < 0.05, ]
  sub <- sub[order(-sub$avg_log2FC), ]
  paste(utils::head(sub$gene, n), collapse = ", ")
}

## ===========================================================================
## SHEET 2 - Integrated cluster annotation (authoritative, hand-curated)
## Grounded in docs/cluster_classification_epithelial.md
## ===========================================================================
int_anno <- data.frame(
  Cluster = as.character(0:14),
  Annotation_label = c(
    "Chondrogenic / fibrochondrocytic (on-axis mesenchymal endpoint)",   #0
    "Epithelial baseline (uUSC)",                                         #1
    "Proliferating epithelial (M/G2M)",                                  #2
    "Epithelial, renal PEC/PT-like",                                     #3
    "Proliferating epithelial (M/G2M)",                                  #4
    "Smooth muscle / contractile (OFF-axis)",                            #5
    "Proliferating epithelial (G1/S)",                                   #6
    "Strongly epithelial, urothelial-like (CDH1+ intermediate core)",    #7
    "Chondrogenic endpoint (cartilage atlas hit)",                       #8
    "Proliferating epithelial",                                          #9
    "Myofibroblast / mesenchymal-stromal (OFF-axis)",                    #10
    "Cartilage-like, weakly defined",                                    #11
    "Neuronal-like (OFF-axis, small)",                                   #12
    "Proliferating epithelial (cycling root)",                           #13
    "Small elastic-fibre / undefined"                                    #14
  ),
  Classification = c(
    "epithelial-derived, mesenchymal (chondrogenic axis)",  #0
    "epithelial",                                            #1
    "epithelial (cycling)",                                  #2
    "epithelial",                                            #3
    "epithelial (cycling)",                                  #4
    "non-epithelial (off-trajectory)",                       #5
    "epithelial (cycling)",                                  #6
    "epithelial",                                            #7
    "epithelial-derived, mesenchymal (chondrogenic axis)",  #8
    "epithelial (cycling)",                                  #9
    "non-epithelial (off-trajectory)",                       #10
    "epithelial-derived, mesenchymal (chondrogenic axis)",  #11
    "non-epithelial (off-trajectory)",                       #12
    "epithelial (cycling)",                                  #13
    "epithelial (uncertain)"                                 #14
  ),
  On_chondrogenic_trajectory = c(
    "yes (endpoint)", "yes (root/baseline)", "yes", "yes", "yes",
    "no (removed in pseudotime reanalysis)", "yes", "yes (intermediate)",
    "yes (endpoint)", "yes",
    "no (removed in pseudotime reanalysis)", "yes (endpoint)",
    "no (candidate removal)", "yes (cycling root)", "yes (borderline)"
  ),
  Key_markers = c(
    "COL1A1, DCN, COL1A2, TIMP3, COL5A1",                       #0
    "FGFR2, ABI3BP, KRT8/18/19 (pan-epithelial)",               #1
    "H2BC/H2AC (histones), MKI67, TOP2A",                       #2
    "SLC17A1, SLC17A3, CLDN4",                                  #3
    "PIF1, UBE2C, TOP2A, MKI67, PLK1",                          #4
    "CNN1, LMOD1, TAGLN, ACTA2",                                #5
    "CCNE2, E2F1, E2F2, CDC6, MCM10",                           #6
    "CDH1, ESRP1, KRT17, GRHL2, CLDN7, EPCAM",                  #7
    "DCN, SLPI, CLDN10, AQP3, CLDN4, EPCAM",                    #8
    "MKI67, TOP2A (mostly ENSG/uncharacterised)",              #9
    "ACTA2, TAGLN, CNN1, LMOD1, COL1A1/2, LUM, CDH2",           #10
    "LRMDA, LRP1B (mostly ncRNA); maps to cartilage atlas",     #11
    "SNAP25, CNTN6, GALNT13, RIPOR2",                          #12
    "DEPDC1, TOP2A, AURKA, MKI67",                             #13
    "VGF, FBN2, ADAMTS17, MME, NETO1"                          #14
  ),
  stringsAsFactors = FALSE
)
int_anno <- merge(int_anno, int_counts[, c("cluster", "n", "dominant_stage")],
                  by.x = "Cluster", by.y = "cluster", all.x = TRUE)
names(int_anno)[names(int_anno) == "n"] <- "n_cells"
# reproduced-from-data top markers for cross-check
int_anno$Top_DE_markers_by_log2FC <- sapply(int_anno$Cluster, top_markers, deg = deg_int)
int_anno <- int_anno[order(as.integer(int_anno$Cluster)), ]
int_anno <- int_anno[, c("Cluster", "n_cells", "dominant_stage",
                         "Annotation_label", "Classification",
                         "On_chondrogenic_trajectory",
                         "Key_markers", "Top_DE_markers_by_log2FC")]

## ===========================================================================
## SHEET 3/4 - uUSC and chUSC cluster annotation (data-driven, no invented labels)
## ===========================================================================
# uUSC: dominant renal/stromal module score per cluster
mod <- read_csv0(file.path(tab_dir, "uUSC_annotation", "uUSC_cluster_module_scores.csv"))
mod$cluster <- as.character(mod$cluster)
score_cols <- setdiff(names(mod), "cluster")
pretty_panel <- function(x) sub("_score1$", "", x)
uusc_dom <- data.frame(
  Cluster = mod$cluster,
  Dominant_module_score = sapply(seq_len(nrow(mod)), function(i)
    pretty_panel(score_cols[which.max(as.numeric(mod[i, score_cols]))])),
  stringsAsFactors = FALSE
)
uusc_anno <- data.frame(Cluster = as.character(sort(as.integer(unique(deg_uusc$cluster)))),
                        stringsAsFactors = FALSE)
uusc_anno <- merge(uusc_anno, uusc_counts, by.x = "Cluster", by.y = "cluster", all.x = TRUE)
uusc_anno <- merge(uusc_anno, uusc_dom, by = "Cluster", all.x = TRUE)
uusc_anno$Top_DE_markers_by_log2FC <- sapply(uusc_anno$Cluster, top_markers, deg = deg_uusc)
uusc_anno <- uusc_anno[order(as.integer(uusc_anno$Cluster)), ]

chusc_anno <- data.frame(Cluster = as.character(sort(as.integer(unique(deg_chusc$cluster)))),
                         stringsAsFactors = FALSE)
chusc_anno <- merge(chusc_anno, chusc_counts, by.x = "Cluster", by.y = "cluster", all.x = TRUE)
chusc_anno$Top_DE_markers_by_log2FC <- sapply(chusc_anno$Cluster, top_markers, deg = deg_chusc)
chusc_anno <- chusc_anno[order(as.integer(chusc_anno$Cluster)), ]

## ===========================================================================
## SHEET 5 - Marker-panel genes shown in figures (explicit gene -> panel list)
## Source: curated panels hard-coded in the published revision scripts.
## ===========================================================================
panel_row <- function(panel, genes, context, src)
  data.frame(Panel = panel, Gene = genes, Context = context, Source_script = src,
             stringsAsFactors = FALSE)

panels <- rbind(
  # uUSC renal/stromal annotation panels (script 02) -- Fig "Full marker panel
  # uUSC" / "Marker uUSC dotplot" / "Curated Marker Overview"
  panel_row("PEC (parietal epithelial)", c("PAX8","PAX2","CLDN1","CLDN2","KRT8","KRT18","EPCAM","CD24","ANXA3","AKAP12"), "uUSC annotation (FeaturePlot/DotPlot)", "02_uUSC_annotation_and_developmental_potential.R"),
  panel_row("PT (proximal tubule)", c("LRP2","CUBN","SLC34A1","AQP1","ALDOB","SLC5A2"), "uUSC annotation", "02_uUSC_annotation_and_developmental_potential.R"),
  panel_row("DTL (descending thin limb)", c("AQP1","SLC14A2","CLDN10"), "uUSC annotation", "02_uUSC_annotation_and_developmental_potential.R"),
  panel_row("TAL (thick ascending limb)", c("UMOD","SLC12A1","KCNJ1"), "uUSC annotation", "02_uUSC_annotation_and_developmental_potential.R"),
  panel_row("Urothelial", c("KRT13","KRT17","KRT19","UPK1A","UPK2","UPK3A","EPCAM"), "uUSC annotation", "02_uUSC_annotation_and_developmental_potential.R"),
  panel_row("Stromal / fibroblast", c("COL1A1","COL1A2","COL3A1","DCN","LUM","THY1"), "uUSC annotation", "02_uUSC_annotation_and_developmental_potential.R"),
  panel_row("Smooth muscle", c("ACTA2","TAGLN","CNN1","MYL9","TPM2","CALD1"), "uUSC annotation", "02_uUSC_annotation_and_developmental_potential.R"),
  panel_row("Cycling / proliferation", c("MKI67","TOP2A","UBE2C","CENPF","PCNA","TYMS"), "uUSC annotation", "02_uUSC_annotation_and_developmental_potential.R"),
  # Cartilage reference subtype panels (script 04) -- Fig "Reference atlas"
  panel_row("Homeostatic articular chondrocyte", c("PRG4","CILP","FRZB","CRTAC1","MATN3"), "cartilage reference annotation", "04_cartilage_reference_build_and_annotation.R"),
  panel_row("Mature chondrocyte", c("SOX9","SOX5","SOX6","COL2A1","ACAN","COMP"), "cartilage reference annotation", "04_cartilage_reference_build_and_annotation.R"),
  panel_row("Hypertrophic chondrocyte", c("COL10A1","RUNX2","MMP13","SPP1","IBSP","ALPL"), "cartilage reference annotation", "04_cartilage_reference_build_and_annotation.R"),
  panel_row("Fibrochondrocyte", c("COL1A1","COL1A2","THY1","DCN","LUM"), "cartilage reference annotation", "04_cartilage_reference_build_and_annotation.R"),
  panel_row("Proliferative (reference)", c("MKI67","TOP2A","UBE2C","BIRC5"), "cartilage reference annotation", "04_cartilage_reference_build_and_annotation.R"),
  # Integrated chondrogenic state-score signatures (script 06) -- Fig
  # "Cartilage and Offtarget Signatures" / "Cartilage state redistribution"
  panel_row("Homeostatic articular (state score)", c("PRG4","CILP","FRZB","CRTAC1","MATN3"), "integrated state scores (AddModuleScore)", "06_chondrogenic_state_scores_and_artifact_checks.R"),
  panel_row("Mature chondrocyte (state score)", c("SOX9","SOX5","SOX6","COL2A1","ACAN","COMP"), "integrated state scores", "06_chondrogenic_state_scores_and_artifact_checks.R"),
  panel_row("Hypertrophic (state score)", c("COL10A1","RUNX2","MMP13","SPP1","IBSP","ALPL"), "integrated state scores", "06_chondrogenic_state_scores_and_artifact_checks.R"),
  panel_row("Fibrochondrocyte (state score)", c("COL1A1","COL1A2","THY1","DCN","LUM"), "integrated state scores", "06_chondrogenic_state_scores_and_artifact_checks.R"),
  panel_row("Fibroblast (state score)", c("COL1A1","COL1A2","DCN","LUM","THY1","FBLN1"), "integrated state scores", "06_chondrogenic_state_scores_and_artifact_checks.R"),
  panel_row("Smooth muscle contractile (state score)", c("ACTA2","TAGLN","CNN1","MYL9","TPM2","CALD1"), "integrated state scores", "06_chondrogenic_state_scores_and_artifact_checks.R"),
  panel_row("Mesenchymal (state score)", c("VIM","ENG","NT5E","THY1","CXCL14","COL1A1"), "integrated state scores", "06_chondrogenic_state_scores_and_artifact_checks.R")
)

## ===========================================================================
## SHEET 1 - README / Legend
## ===========================================================================
readme <- data.frame(
  Item = c(
    "Title",
    "Purpose",
    "Donor / scope",
    "Sheet: Cluster_annotation_integrated",
    "Sheet: Cluster_annotation_uUSC",
    "Sheet: Cluster_annotation_chUSC",
    "Sheet: Marker_panels_in_figures",
    "Sheet: DEG_full_integrated",
    "Sheet: DEG_full_uUSC",
    "Sheet: DEG_full_chUSC",
    "DEG method (uUSC, chUSC)",
    "DEG method (integrated)",
    "Column: avg_log2FC",
    "Column: pct.1 / pct.2",
    "Column: p_val_adj",
    "Annotation basis",
    "IMPORTANT - named cartilage-state percentages",
    "Reproducibility"
  ),
  Description = c(
    "Cluster annotation, figure marker-panel definitions, and complete per-cluster DEG lists (Additional file for Reviewer point 2).",
    "Provides (i) explicit annotation of every cluster, (ii) the exact gene composition of every marker panel shown in the figures, and (iii) complete differential-expression lists per cluster (not Top-N).",
    "All single-cell data derive from a single donor (n=1). Annotations and trajectories are hypothesis-generating; cluster labels describe transcriptional states, not validated cell identities.",
    "Integrated uUSC+chUSC object (27,330 cells, 15 clusters). Curated labels with classification (epithelial vs off-trajectory non-epithelial), on-trajectory status, key markers, and data-derived top DE markers.",
    "uUSC object (9 clusters). Top DE markers and the dominant renal/stromal module score per cluster (data-driven; no invented subtype labels).",
    "chUSC object (10 clusters). Top DE markers per cluster (subtype labels were not part of the original annotation and are not invented here).",
    "Every gene in every marker panel/signature shown in the figures, mapped to its panel, figure context, and the source script.",
    "Complete DEG list, integrated clusters.",
    "Complete DEG list, uUSC clusters.",
    "Complete DEG list, chUSC clusters.",
    "Seurat FindAllMarkers, only.pos=TRUE, min.pct=0.25, logfc.threshold=0.25 (Wilcoxon rank-sum).",
    "Seurat FindAllMarkers, assay=RNA, only.pos=TRUE, min.pct=0.15, logfc.threshold=0.25, return.thresh=0.05 (Wilcoxon rank-sum).",
    "Average log2 fold-change of the cluster vs all other cells.",
    "Fraction of cells expressing the gene inside (pct.1) vs outside (pct.2) the cluster.",
    "Bonferroni-adjusted p-value.",
    "Integrated cluster labels follow the documented epithelial/non-epithelial classification (cluster_classification_epithelial.md). The whole dataset is epithelial-derived (KRT8/18/19 pan-positive); 'non-epithelial' denotes off-trajectory foreign identities (smooth muscle, myofibroblast, neuronal-like), not the mesenchymal chondrogenic endpoint.",
    "The cluster->named-cartilage-state lookup is not part of the public code, so named cartilage-state percentages (e.g. 70.9%/28.9%) are NOT exactly reproducible and are deliberately NOT reported here. Atlas mapping is summarised probabilistically (transfer scores) elsewhere.",
    "Generated from pipeline marker tables in scRNA-Seq/revision/revision_outputs/ by scRNA-Seq/revision/13_deg_supplementary_table.R. No re-computation of Seurat objects."
  ),
  stringsAsFactors = FALSE
)

## ===========================================================================
## Write formatted workbook
## ===========================================================================
wb <- createWorkbook()
hdr <- createStyle(textDecoration = "bold", fgFill = "#1F4E78", fontColour = "white",
                   halign = "left", valign = "center", border = "TopBottomLeftRight",
                   borderColour = "#BFBFBF")
wrap <- createStyle(wrapText = TRUE, valign = "top")

add_sheet <- function(name, df, widths = NULL, wrap_cols = NULL, freeze_col = 1) {
  addWorksheet(wb, name)
  writeData(wb, name, df, headerStyle = hdr, withFilter = TRUE)
  freezePane(wb, name, firstActiveRow = 2, firstActiveCol = freeze_col + 1)
  if (is.null(widths)) widths <- "auto"
  setColWidths(wb, name, cols = seq_len(ncol(df)), widths = widths)
  if (!is.null(wrap_cols))
    addStyle(wb, name, wrap, rows = 2:(nrow(df) + 1), cols = wrap_cols,
             gridExpand = TRUE, stack = TRUE)
  invisible(NULL)
}

# 1 README
addWorksheet(wb, "README")
writeData(wb, "README", readme, headerStyle = hdr)
setColWidths(wb, "README", cols = 1, widths = 34)
setColWidths(wb, "README", cols = 2, widths = 110)
addStyle(wb, "README", wrap, rows = 2:(nrow(readme) + 1), cols = 2,
         gridExpand = TRUE, stack = TRUE)
freezePane(wb, "README", firstActiveRow = 2)

# 2 integrated annotation
add_sheet("Cluster_annotation_integrated", int_anno,
          widths = c(8, 9, 14, 46, 40, 30, 38, 38),
          wrap_cols = c(4, 5, 6, 7, 8))
# 3 uUSC annotation
add_sheet("Cluster_annotation_uUSC", uusc_anno,
          widths = c(8, 9, 26, 60), wrap_cols = 4)
# 4 chUSC annotation
add_sheet("Cluster_annotation_chUSC", chusc_anno,
          widths = c(8, 9, 60), wrap_cols = 3)
# 5 marker panels
add_sheet("Marker_panels_in_figures", panels,
          widths = c(38, 12, 34, 52))
# 6-8 full DEGs
add_sheet("DEG_full_integrated", deg_int, widths = c(8, 16, 12, 9, 9, 14, 14))
add_sheet("DEG_full_uUSC",       deg_uusc, widths = c(8, 16, 12, 9, 9, 14, 14))
add_sheet("DEG_full_chUSC",      deg_chusc, widths = c(8, 16, 12, 9, 9, 14, 14))

saveWorkbook(wb, out_xlsx, overwrite = TRUE)

cat("Wrote:", out_xlsx, "\n")
cat("Sheets: README, Cluster_annotation_integrated/uUSC/chUSC,",
    "Marker_panels_in_figures, DEG_full_integrated/uUSC/chUSC\n")
cat("DEG rows  integrated:", nrow(deg_int),
    " uUSC:", nrow(deg_uusc), " chUSC:", nrow(deg_chusc), "\n")
cat("Clusters  integrated:", length(unique(deg_int$cluster)),
    " uUSC:", length(unique(deg_uusc$cluster)),
    " chUSC:", length(unique(deg_chusc$cluster)), "\n")
cat("Panel genes:", nrow(panels), "rows across", length(unique(panels$Panel)), "panels\n")
