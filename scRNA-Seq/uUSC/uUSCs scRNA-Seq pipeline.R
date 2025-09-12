library(Matrix)
library(Seurat)
library(dplyr)
library(ggplot2)
library(devtools)

matrix_path   <- "count_matrix.mtx.gz"
genes_path    <- "all_genes.csv.gz"
metadata_path <- "cell_metadata.csv.gz"


expr_mat  <- readMM(gzfile(matrix_path))
gene_info <- read.csv(gzfile(genes_path), header = TRUE, stringsAsFactors = FALSE)
cell_meta <- read.csv(gzfile(metadata_path), header = TRUE, stringsAsFactors = FALSE)

stopifnot(nrow(gene_info) == ncol(expr_mat)) 
stopifnot(nrow(cell_meta) == nrow(expr_mat))  


rownames(expr_mat) <- cell_meta$bc_wells
colnames(expr_mat) <- gene_info$gene_id


library(tibble)
cell_meta2 <- column_to_rownames(cell_meta, var = "bc_wells")
cell_meta2 <- cell_meta2[rownames(expr_mat), ]  # reorder


counts_mat <- t(expr_mat)

gene_symbols <- make.unique(gene_info$gene_name)
rownames(counts_mat) <- gene_symbols
colnames(counts_mat) <- rownames(cell_meta2)


sce <- CreateSeuratObject(
  counts    = counts_mat,
  meta.data = cell_meta2,
  project   = "AS_U_scRNA"
)


sce <- NormalizeData(sce, verbose = FALSE)
sce <- PercentageFeatureSet(
  object   = sce,
  pattern  = "^MT-",
  col.name = "percent.mt"
)

VlnPlot(
  object  = sce,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  ncol     = 3
)


FeatureScatter(sce, "nCount_RNA", "nFeature_RNA") + ggtitle("Genes vs UMIs")
FeatureScatter(sce, "nCount_RNA", "percent.mt")   + ggtitle("UMIs vs % mito")


qc_metrics <- sce[[]] %>%
  select(nFeature_RNA, nCount_RNA, percent.mt)
thresholds <- qc_metrics %>%
  summarise(
    low_feature   = quantile(nFeature_RNA, 0.01),
    high_feature  = quantile(nFeature_RNA, 0.99),
    low_count     = quantile(nCount_RNA, 0.01),
    high_count    = quantile(nCount_RNA, 0.99),
    mt_95         = quantile(percent.mt, 0.95)
  )
print(thresholds)

ggplot(qc_metrics, aes(x = nFeature_RNA)) +
  geom_density() +
  geom_vline(aes(xintercept = low_feature), data = thresholds, linetype = "dashed") +
  geom_vline(aes(xintercept = high_feature), data = thresholds, linetype = "dashed") +
  ggtitle("Gene count distribution with 1% and 99% quantiles")

ggplot(qc_metrics, aes(x = percent.mt)) +
  geom_density() +
  geom_vline(aes(xintercept = mt_95), data = thresholds, linetype = "dashed") +
  ggtitle("Percent MT distribution with 95% quantile")

lf <- thresholds$low_feature
hf <- thresholds$high_feature
mtc <- thresholds$mt_95
sce <- subset(sce, subset = nFeature_RNA > lf & nFeature_RNA < hf & percent.mt < mtc)


sce <- FindVariableFeatures(sce, selection.method = "vst", nfeatures = 2000)
sce <- ScaleData(sce, vars.to.regress = c("nCount_RNA", "percent.mt"))
sce <- RunPCA(sce, features = VariableFeatures(sce))
sce <- RunUMAP(sce, dims = 1:20)
sce <- FindNeighbors(sce, dims = 1:20)
sce <- FindClusters(sce, resolution = 0.5)



DimPlot(sce, reduction = "umap", label = TRUE) + ggtitle("UMAP of USCs")
markers <- FindAllMarkers(sce, only.pos = TRUE, min.pct = 0.25)
head(markers)

saveRDS(sce, file = "AS_U_scRNA_seurat_thresholded.rds")


top5 <- markers %>% group_by(cluster) %>% slice_max(order_by = avg_log2FC, n = 5)
print(top5)


top1 <- markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC)) %>%
  slice_head(n = 1)  # Takes the top row per cluster

top1_genes <- setNames(top1$gene, top1$cluster)


sce$top_marker <- plyr::mapvalues(
  x = as.character(Idents(sce)),
  from = levels(sce),
  to   = top1_genes
)

DimPlot(sce, group.by = "top_marker", label = TRUE) + 
  ggtitle("UMAP of USCs (Top marker)")


# cellmarker 2.0

library(dplyr)
library(readxl)
library(Seurat)
library(tidyverse)

cm <- read_excel(
  path  = "W:/humangenetik/data/AG Thiel/Mitarbeiter/Alexander/USCs/scRNA-Seq/Cell_marker_Seq.xlsx",
  sheet = 1
)


unique(cm$tissue_class)
unique(cm$tissue_type)


best_tissues <- c(
  "Urine",
  "Urethra",
  "Bladder",
  "Bladder mucosa",
  "Kidney",
  "Fetal kidney",
  "Embryonic Kidney",
  "Glomerulus",
  "Renal glomerulus"
)


marker_sets_best <- cm %>%
  filter(
    species     == "Human",
    tissue_type %in% best_tissues,
    cell_type   == "Normal cell"      # <— add this line
  ) %>%
  group_by(tissue_type) %>%
  summarize(genes = list(unique(Symbol))) %>%
  deframe()


lapply(marker_sets_best, length)


marker_sets_clean <- lapply(marker_sets_best, function(g) g[!is.na(g)])

marker_sets_clean <- lapply(marker_sets_clean, function(g) {
  g2 <- toupper(trimws(g))
  unique(g2)
})

names(marker_sets_clean) <- make.names(names(marker_sets_clean))

gene2tissue <- stack(marker_sets_clean)

shared <- gene2tissue %>%
  group_by(values) %>%
  summarize(n = n_distinct(ind)) %>%
  filter(n > 1) %>%
  pull(values)

marker_sets_unique <- lapply(marker_sets_clean, function(g) setdiff(g, shared))

sapply(marker_sets_unique, length)

sce <- AddModuleScore(
  object   = sce,
  features = marker_sets_unique,
  name     = names(marker_sets_unique),
  verbose  = FALSE
)


library(AUCell)


expr <- as.matrix(GetAssayData(sce, slot="data"))
cells_rankings <- AUCell_buildRankings(expr, plotStats=FALSE)


geneSets <- marker_sets_unique 


aucResults <- AUCell_calcAUC(geneSets, cells_rankings)

aucMat <- as.data.frame(t(getAUC(aucResults)))
colnames(aucMat) <- paste0(names(geneSets), " AUC")
sce <- AddMetaData(sce, aucMat)

library(Seurat)
library(patchwork)

p1 <- FeaturePlot(
  sce,
  features = "Bladder AUC",
  reduction = "umap",
  pt.size = 0.5,
  cols = c("grey", "firebrick3")
) +
  theme_void() +
  theme(
    plot.title     = element_text(size = 18, face = "bold", hjust = 0.5),
    legend.position = "none")


p2 <- FeaturePlot(
  sce,
  features = "Kidney AUC",
  reduction = "umap",
  pt.size = 0.5,
  cols = c("grey", "firebrick3")
) +
  theme_void() +
  theme(
    plot.title     = element_text(size = 18, face = "bold", hjust = 0.5),
    legend.text    = element_text(size = 12),
    legend.title   = element_text(size = 12)
  )

p1 + p2 + plot_layout(ncol = 2, guides = "collect")



# https://www.cell.com/heliyon/fulltext/S2405-8440(24)14598-7


ref <- readRDS("W:/humangenetik/data/AG Thiel/Mitarbeiter/Alexander/USCs/scRNA-Seq/AS-U/ref.RDS")
head(ref[[]])  
sce <- readRDS("W:/humangenetik/data/AG Thiel/Mitarbeiter/Alexander/USCs/scRNA-Seq/AS-U/AS_U_scRNA_seurat_thresholded.rds")

anchors <- FindTransferAnchors(reference = ref, query = sce, dims = 1:30)

predictions <- TransferData(
  anchorset = anchors,
  refdata = ref$Leveled_Names,
  dims = 1:30
)


sce$predicted.id <- predictions$predicted.id
sce$prediction.score.max <- predictions$prediction.score.max
sce$predicted.id <- stringr::str_wrap(sce$predicted.id, width = 40)


DimPlot(sce, group.by = "predicted.id") +
  ggtitle("Predicted Cell Types") +
  theme(
    legend.text  = element_text(size = 13),
    legend.title = element_text(size = 13, face = "bold")
  )

cluster_colors <- c(
  "0" = "#e41a1c",  # red
  "1" = "#377eb8",  # blue
  "2" = "#4daf4a",  # green
  "3" = "#984ea3",  # purple
  "4" = "#FF7F00",  # orange
  "5" = "#FFFF33",  # yellow
  "6" = "#A65628",  # brown
  "7" = "#F781BF",  # pink
  "8" = "#999999"   # gray
)

new_labels <- c(
  "Ascending Loop of Henle" = "ALH",
  "Parietal Epithelium, Late Proximal\nTubule, & Descending Thin Limb" = "PECs/LPT/DTL",
  "Proximal Tubule" = "PT"
)

sce$predicted.id <- plyr::revalue(sce$predicted.id, new_labels)
VlnPlot(
  sce,
  features  = "prediction.score.max",
  group.by  = "predicted.id",
  pt.size   = 0
) 
VlnPlot(
  sce,
  features  = "prediction.score.max",
  group.by  = "predicted.id",
  pt.size   = 0
) +
  ggtitle("Cell type mapping") +
  theme_minimal(base_size = 14) +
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
  xlab(NULL) +
  ylab("Confidence")


VlnPlot(
  sce,
  features = "prediction.score.max",
  group.by = "seurat_clusters",
  pt.size = 0,
  cols = cluster_colors
) +
  ggtitle("PECs/LPT/DTL mapping") +
  theme_minimal(base_size = 14) +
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
  xlab(NULL) +
  ylab("Confidence")



library(CytoTRACE2)


sce <- Seurat::FindVariableFeatures(sce, selection.method = "vst", nfeatures = 10000)
sce_hvg <- sce[Seurat::VariableFeatures(sce), ]


result <- cytotrace2(
  input = sce_hvg,
  is_seurat = TRUE,
  species = "human",
  slot_type = "counts",
  batch_size = 2500,           
  smooth_batch_size = 500,
  ncores = 1                    
)

plots <- plotData(
  cytotrace2_result = result,
  is_seurat = TRUE
)

plots$CytoTRACE2_UMAP
plots$CytoTRACE2_Potency_UMAP
plots$CytoTRACE2_Relative_UMAP

library(ggplot2)
library(ggrepel)
library(grid)    # for unit()



p_ct <- plots$CytoTRACE2_UMAP +
  theme_void() +
  theme(
    legend.position = "right",
    plot.title      = element_text(size = 18, face = "bold", hjust = 0.5),
    legend.text     = element_text(size = 12),
    legend.title    = element_text(size = 14)
  )


umap_mat <- Embeddings(sce, "umap")   # matrix of cells × UMAP dims
xr <- range(Embeddings(sce, "umap")[,1])
yr <- range(Embeddings(sce, "umap")[,2])
dx <- diff(xr) * 0.20
dy <- diff(yr) * 0.20

p_ct +
  # give a 3% left‐padding so our Y‐label shows
  scale_x_continuous(expand = expansion(mult = c(0.03, 0))) +
  # give a bit of top‐padding so the Y‐arrowhead shows
  scale_y_continuous(expand = expansion(mult = c(0, 0.03))) +
  coord_cartesian(clip = "off") +
  
  annotate(
    "segment",
    x    = xr[1], xend = xr[1] + dx,
    y    = yr[1], yend = yr[1],
    arrow     = arrow(length = unit(0.2, "cm"), type = "closed"),
    linewidth = 1
  ) +
  annotate(
    "segment",
    x    = xr[1], xend = xr[1],
    y    = yr[1], yend = yr[1] + dy,
    arrow     = arrow(length = unit(0.2, "cm"), type = "closed"),
    linewidth = 1
  ) +
  annotate(
    "text",
    x      = xr[1],
    y      = yr[1] - 0.03 * diff(yr),
    label  = "UMAP1",
    hjust  = 0, vjust = 1,
    size   = 5
  ) +
  annotate(
    "text",
    x      = xr[1] - 0.03 * diff(xr),
    y      = yr[1],
    label  = "UMAP2",
    hjust  = 0, vjust = 0,
    angle  = 90,
    size   = 5
  ) +
  theme(
    plot.title   = element_text(hjust = 0.5, face = "bold", size = 18),
    legend.text  = element_text(size = 12),
    legend.title = element_text(size = 14),
    plot.margin  = unit(c(1,1,1,1), "cm")  # just in case
  ) +
  ggtitle("CytoTRACE2")

library(dplyr)
library(Seurat)
library(clusterProfiler)
library(org.Hs.eg.db)
library(patchwork)
library(dorothea)
library(viper)
library(limma)
library(ComplexHeatmap)
library(circlize)
library(ggplot2)
library(tidyr)
library(viridis)

sce$CytoTRACE2_Score <- result@meta.data$CytoTRACE2_Score
sce$CytoTRACE2_Potency <- result@meta.data$CytoTRACE2_Potency

sce$stemness_group <- case_when(
  sce$CytoTRACE2_Score > quantile(sce$CytoTRACE2_Score, 0.8) ~ "full_stemness",
  sce$CytoTRACE2_Score > quantile(sce$CytoTRACE2_Score, 0.6) ~ "high_stemness",
  sce$CytoTRACE2_Score > quantile(sce$CytoTRACE2_Score, 0.4) ~ "mid_stemness",
  sce$CytoTRACE2_Score > quantile(sce$CytoTRACE2_Score, 0.2) ~ "low_stemness",
  TRUE ~ "differentiated"
)

sce$stemness_group <- factor(sce$stemness_group, levels = c("differentiated", "low_stemness", "mid_stemness", "high_stemness", "full_stemness"))
Idents(sce) <- sce$stemness_group


deg <- FindMarkers(
  sce,
  ident.1 = "full_stemness",
  ident.2 = "differentiated",
  logfc.threshold = 0.25,
  min.pct = 0.1
)


deg_entrez <- bitr(
  rownames(deg)[deg$p_val_adj < 0.05],
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

all(rownames(deg) %in% deg_entrez$SYMBOL)
all(deg_entrez$SYMBOL %in% rownames(deg))

deg_entrez_merged <- merge(deg_entrez, deg, by.x = "SYMBOL", by.y = "row.names")

up_genes <- deg_entrez_merged$ENTREZID[deg_entrez_merged$avg_log2FC > 0]
down_genes <- deg_entrez_merged$ENTREZID[deg_entrez_merged$avg_log2FC < 0]
up_genes <- up_genes[!is.na(up_genes)]
down_genes <- down_genes[!is.na(down_genes)]



kegg_stemmy <- enrichKEGG(gene = up_genes, organism = "hsa")
kegg_diff <- enrichKEGG(gene = down_genes, organism = "hsa")


p1 <- dotplot(kegg_stemmy, showCategory = 10) + ggtitle("KEGG Full Stemness Cluster")
p2 <- dotplot(kegg_diff, showCategory = 10) + ggtitle("KEGG Very Diff Cluster")
p1 + p2


deg_entrez <- merge(deg_entrez, deg, by.x = "SYMBOL", by.y = "row.names")


go_stemmy <- enrichGO(
  gene = deg_entrez$ENTREZID[deg_entrez$avg_log2FC > 0],
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)

go_diff <- enrichGO(
  gene = deg_entrez$ENTREZID[deg_entrez$avg_log2FC < 0],
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)


p3 <- dotplot(go_stemmy, showCategory = 10) + ggtitle("GO BP Full Stemness Cluster")
p4 <- dotplot(go_diff, showCategory = 10) + ggtitle("GO BP Very Diff Cluster")
p3 + p4

save.image(file = "W:/humangenetik/data/AG Thiel/Mitarbeiter/Alexander/USCs/scRNA-Seq/AS-U/scRNAseq.RData")


library(dplyr)
library(Seurat)
library(clusterProfiler)
library(org.Hs.eg.db)
library(patchwork)
library(dorothea)
library(viper)
library(limma)
library(ComplexHeatmap)
library(circlize)
library(ggplot2)
library(tidyr)
library(viridis)

keep <- rowSums(GetAssayData(sce, slot = "counts") > 0) > 0.05 * ncol(sce)
sce <- subset(sce, features = rownames(sce)[keep])


data(dorothea_hs, package = "dorothea")
regulon_df <- dorothea_hs %>% filter(confidence %in% c("A", "B"))
regulon <- dorothea::df2regulon(regulon_df)

expr <- as.matrix(GetAssayData(sce, slot = "data"))
tf_activity <- viper(expr, regulon, minsize = 5)


sce@meta.data <- cbind(sce@meta.data, t(tf_activity))


sce$stemness_group <- factor(sce$stemness_group)

design <- model.matrix(~0 + sce$stemness_group)
colnames(design) <- levels(sce$stemness_group)

cont <- makeContrasts(full_stemness - differentiated, levels = design)
fit <- lmFit(tf_activity, design)
fit2 <- contrasts.fit(fit, cont) %>% eBayes()

topTable(fit2, number = 10)


cor_results <- apply(tf_activity, 1, function(tf) {
  cor.test(tf, sce$CytoTRACE2_Score, method = "spearman")
})

cor_df <- data.frame(
  TF = names(cor_results),
  correlation = sapply(cor_results, function(x) x$estimate),
  p_value = sapply(cor_results, function(x) x$p.value)
)

cor_df$adj_p_value <- p.adjust(cor_df$p_value, method = "BH")
cor_df <- cor_df[order(-abs(cor_df$correlation)), ]
head(cor_df)

top_tfs <- cor_df$TF[1:20]

heatmap_data <- tf_activity[top_tfs, order(sce$CytoTRACE2_Score)]
cytotrace_scores <- sce$CytoTRACE2_Score[order(sce$CytoTRACE2_Score)]

col_anno <- HeatmapAnnotation(
  CytoTRACE2 = anno_simple(cytotrace_scores,
                           col = colorRamp2(c(min(cytotrace_scores), max(cytotrace_scores)),
                                            c("blue", "red")),
                           border = TRUE),
  annotation_name_side = "left"
)

Heatmap(
  heatmap_data,
  name = "TF activity",
  top_annotation = col_anno,
  cluster_columns = FALSE,
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 10),
  column_title = "Cells ordered by CytoTRACE2 score",
  column_title_gp = gpar(fontsize = 14)
)

ggplot(data.frame(
  TF_activity = tf_activity["E2F4", ],
  Stemness = sce$CytoTRACE2_Score
), aes(x = Stemness, y = TF_activity)) +
  geom_point(alpha = 0.5, size = 1.2, color = "black") +
  geom_smooth(method = "lm", color = "#377EB8", se = TRUE, size = 1) +
  labs(
    title = "E2F4 Activity vs. Stemness (CytoTRACE2)",
    x = "CytoTRACE2 Stemness Score",
    y = "E2F4 Activity (VIPER)"
  ) +
  theme_classic(base_size = 12, base_family = "serif") +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  )




library(ggplot2)
library(dplyr)
library(tidyr)       
library(viridis)
library(ggrepel)
library(ggnewscale)
library(forcats)
library(ggrepel)

umap_df$stemness_group <- sce$stemness_group

# Prepare TF activity dataframe with stemness group info
tf_activity_df <- as.data.frame(t(tf_activity))  # cells x TFs
tf_activity_df$stemness_group <- sce$stemness_group

# Convert to long format for aggregation
tf_long <- tf_activity_df %>%
  mutate(cell = rownames(tf_activity_df)) %>%
  pivot_longer(cols = -c(cell, stemness_group), names_to = "TF", values_to = "activity")

# Find TFs uniquely top in one group (max mean activity per TF)
unique_tfs <- avg_tf_stemness %>%
  group_by(TF) %>%
  filter(mean_activity == max(mean_activity)) %>%
  ungroup()

# Calculate mean TF activity per TF per stemness_group
avg_tf_stemness <- tf_long %>%
  group_by(stemness_group, TF) %>%
  summarise(mean_activity = mean(activity), .groups = "drop")

# Find TFs uniquely top in one group (max mean activity per TF)
unique_tfs <- avg_tf_stemness %>%
  group_by(TF) %>%
  filter(mean_activity == max(mean_activity)) %>%
  ungroup()

# Select top 3 unique TFs per stemness group
top_tfs_unique <- unique_tfs %>%
  group_by(stemness_group) %>%
  slice_max(order_by = mean_activity, n = 3) %>%
  ungroup()

# Define stemness group order for plotting
cluster_order <- c("full_stemness", "high_stemness", "mid_stemness", "low_stemness", "differentiated")

# Compute centroids for each stemness group from UMAP coordinates
cluster_summary <- umap_df %>%
  group_by(stemness_group) %>%
  summarise(
    umap_1 = mean(umap_1, na.rm = TRUE),
    umap_2 = mean(umap_2, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(stemness_group = factor(stemness_group, levels = cluster_order)) %>%
  arrange(stemness_group)

# Prepare curve data connecting cluster centroids
curve_df <- data.frame(
  x = cluster_summary$umap_1[-nrow(cluster_summary)],
  y = cluster_summary$umap_2[-nrow(cluster_summary)],
  xend = cluster_summary$umap_1[-1],
  yend = cluster_summary$umap_2[-1]
)

# Add CytoTRACE2 score to UMAP data
umap_df$CytoTRACE2_Score <- sce$CytoTRACE2_Score

# Compute centroids for each stemness group from UMAP coordinates
cluster_summary <- umap_df %>%
  group_by(stemness_group) %>%
  summarise(
    umap_1 = mean(umap_1, na.rm = TRUE),
    umap_2 = mean(umap_2, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(stemness_group = factor(stemness_group, levels = cluster_order)) %>%
  arrange(stemness_group)

# Prepare curve data connecting cluster centroids
curve_df <- data.frame(
  x = cluster_summary$umap_1[-nrow(cluster_summary)],
  y = cluster_summary$umap_2[-nrow(cluster_summary)],
  xend = cluster_summary$umap_1[-1],
  yend = cluster_summary$umap_2[-1]
)

# Add CytoTRACE2 score to UMAP data
umap_df$CytoTRACE2_Score <- sce$CytoTRACE2_Score

# Prepare centroid data with unique rows (just to be safe)
cluster_centroids <- cluster_summary %>%
  group_by(stemness_group) %>%
  summarise(
    umap_1 = mean(umap_1),
    umap_2 = mean(umap_2)
  ) %>%
  ungroup()

# Join top unique TFs with centroid coordinates for labeling
top_tfs_labeled <- top_tfs_unique %>%
  left_join(cluster_centroids, by = "stemness_group") %>%
  group_by(stemness_group) %>%
  mutate(
    y_label = umap_2 + (row_number() - (n()/2 + 0.5)) * 0.15,
    x_label = umap_1
  ) %>%
  ungroup() %>%
  mutate(stemness_group = factor(stemness_group, levels = cluster_order))

# Define stemness group colors
stem_colors <- c(
  "full_stemness" = "black",
  "high_stemness" = "grey10",
  "mid_stemness" = "grey20",
  "low_stemness" = "grey30",
  "differentiated" = "grey40"
)

# Compute axis positions *before* the plot
xr <- range(umap_df$umap_1)
yr <- range(umap_df$umap_2)
dx <- diff(xr) * 0.1
dy <- diff(yr) * 0.1

# Build plot with arrows inside
ggplot(umap_df, aes(x = umap_1, y = umap_2)) +
  geom_point(aes(color = CytoTRACE2_Score), size = 1.2, alpha = 0.7) +
  scale_color_viridis_c(
    option = "plasma",
    labels = scales::label_percent(accuracy = 1),
    name = "Score (%)"
  ) +
  
  geom_curve(data = curve_df,
             aes(x = x, y = y, xend = xend, yend = yend),
             color = "black", size = 0.8, curvature = 0.2) +
  
  ggnewscale::new_scale_color() +
  
  geom_label_repel(
    data = top_tfs_labeled,
    aes(x = x_label, y = y_label, label = TF, color = stemness_group),  # <-- no fill here
    fill = "white",              # <-- fixed white background
    size = 6,
    fontface = "bold.italic",
    segment.color = "grey50",
    segment.size = 0.5,
    max.overlaps = Inf,
    box.padding = 0.5,
    force = 1.5,
    alpha = 0.85,
    show.legend = FALSE
  ) +
  
  scale_color_manual(name = "Stemness Group", values = stem_colors) +
  
  # === Axis arrows ===
  geom_segment(
    aes(x = xr[1], y = yr[1], xend = xr[1] + dx, yend = yr[1]),
    arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
    linewidth = 1,
    inherit.aes = FALSE
  ) +
  geom_segment(
    aes(x = xr[1], y = yr[1], xend = xr[1], yend = yr[1] + dy),
    arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
    linewidth = 1,
    inherit.aes = FALSE
  ) +
  annotate(
    "text", x = xr[1], y = yr[1] - 0.03 * diff(yr), label = "UMAP1",
    hjust = 0, vjust = 1, size = 5
  ) +
  annotate(
    "text", x = xr[1] - 0.03 * diff(xr), y = yr[1], label = "UMAP2",
    hjust = 0, vjust = 0, angle = 90, size = 5
  ) +
  
  # === Style ===
  theme_minimal() +
  labs(color = "CytoTRACE2 Score") +
  ggtitle("UMAP of TF in Stemness Groups") +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 18),
    legend.text   = element_text(size = 12),
    legend.title  = element_text(size = 14),
    axis.title    = element_blank(),
    axis.text     = element_blank(),
    axis.ticks    = element_blank(),
    panel.grid    = element_blank()
  )


#stem cell pathways

canonical_modules <- list(
  WNT = c(
    "WNT1", "WNT3A", "WNT5A", "FZD1", "FZD7", "LRP6", "TCF7", "LEF1", "CTNNB1", "AXIN2"
  ),
  HEDGEHOG = c(
    "SHH", "PTCH1", "SMO", "GLI1", "GLI2", "GLI3", "SUFU", "HHIP"
  ),
  NOTCH = c(
    "NOTCH1", "NOTCH2", "JAG1", "DLL1", "HES1", "HES5", "HEY1"
  ),
  TGF_BETA = c(
    "TGFB1", "TGFBR1", "TGFBR2", "SMAD2", "SMAD3", "SMAD4", "SMAD7"
  ),
  FGF = c(
    "FGF2", "FGF4", "FGFR1", "FGFR2", "FGFR3"
  ),
  mTOR = c(
    "MTOR", "RICTOR", "RPTOR", "AKT1", "AKT2", "AKT3"
  ),
  PLURIPOTENCY = c(
    "POU5F1", "SOX2", "NANOG", "KLF4", "MYC", "LIN28A"
  )
)

canonical_modules_filtered <- lapply(canonical_modules, function(gene_list) {
  intersect(gene_list, rownames(sce))
})


for (mod in names(canonical_modules_filtered)) {
  sce <- AddModuleScore(sce,
                        features = list(canonical_modules_filtered[[mod]]),
                        name = paste0(mod, "_Score"))
}

Idents(sce) <- sce$stemness_group

# Extract metadata
score_df <- sce@meta.data %>%
  dplyr::select(contains("_Score1"), stemness_group) %>%
  mutate(is_full_stemness = stemness_group == "full_stemness")

library(ggpubr)
library(ggplot2)
library(dplyr)
library(tidyr)

score_df_long <- score_df %>%
  pivot_longer(cols = contains("_Score1"), names_to = "Module", values_to = "Score")

# Filter to just "full_stemness" and "differentiated"
score_df_long <- score_df_long %>%
  filter(stemness_group %in% c("full_stemness", "differentiated")) %>%
  mutate(group = factor(stemness_group, levels = c("differentiated", "full_stemness"),
                        labels = c("Differentiated", "Full Stemness")))

ggboxplot(score_df_long,
          x = "Module",
          y = "Score",
          color = "group",
          add = "jitter",
          add.params = list(size = 1, alpha = 0.4, jitter = 0.2)) +
  stat_compare_means(
    aes(group = group),
    method = "wilcox.test",
    label = "p.signif"
  ) +
  labs(title = "Stem Cell Pathway Scores: Full Stemness vs Differentiated",
       y = "Module Score",
       x = "Pathway",
       color = "Group")


library(dplyr)

# Compute median difference between the groups for each module
score_diff_summary <- score_df_long %>%
  group_by(Module, group) %>%
  summarise(median_score = median(Score), .groups = "drop") %>%
  pivot_wider(names_from = group, values_from = median_score) %>%
  mutate(diff = `Full Stemness` - `Differentiated`) %>%
  arrange(desc(diff))

top_winner <- score_diff_summary$Module[1]
top_loser  <- score_diff_summary$Module[nrow(score_diff_summary)]

top_modules <- c(top_winner, top_loser)

score_df_top <- score_df_long %>%
  filter(Module %in% top_modules)

ggboxplot(score_df_top,
          x = "Module",
          y = "Score",
          color = "group",
          add = "jitter",
          add.params = list(size = 1, alpha = 0.4, jitter = 0.2)) +
  stat_compare_means(
    aes(group = group),
    method = "wilcox.test",
    label = "p.signif"
  ) +
  labs(title = "Very Stemlike vs Differentiated",
       y = "Module Score",
       x = "Pathway",
       color = "Group") +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

library(ggplot2)
library(dplyr)

cluster_order <- c("full_stemness", "high_stemness", "mid_stemness", "low_stemness", "differentiated")

meta_data_clean <- sce@meta.data[, !duplicated(colnames(sce@meta.data))]

# Filter the cleaned metadata, not the original
filtered_cells <- meta_data_clean %>%
  filter(stemness_group %in% cluster_order) %>%
  mutate(stemness_group = factor(stemness_group, levels = cluster_order))

# Subset CytoTRACE scores accordingly
cyto_score_filtered <- sce$CytoTRACE2_Score[rownames(filtered_cells)]

df_winner <- filtered_cells %>%
  dplyr::select(all_of(top_winner), stemness_group) %>%   # include stemness_group explicitly
  mutate(
    CytoTRACE2_Score = cyto_score_filtered,
    Module_Score = .[[top_winner]],
    Stemness_Group = factor(stemness_group, levels = cluster_order)
  )

df_loser <- filtered_cells %>%
  dplyr::select(all_of(top_loser), stemness_group) %>%  # include stemness_group explicitly
  mutate(
    CytoTRACE2_Score = cyto_score_filtered,
    Module_Score = .[[top_loser]],
    Stemness_Group = factor(stemness_group, levels = cluster_order)
  )

library(ggplot2)

# Calculate Spearman correlation for top winner module
rho_winner <- cor(df_winner$CytoTRACE2_Score, df_winner$Module_Score, method = "spearman")
rho_winner_lbl <- paste0("Spearman ρ = ", round(rho_winner, 2))

# Plot for top winner module with annotation
p_winner <- ggplot(df_winner, aes(x = CytoTRACE2_Score, y = Module_Score, color = Stemness_Group)) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "black") +
  annotate("text",
           x = min(df_winner$CytoTRACE2_Score, na.rm = TRUE),
           y = max(df_winner$Module_Score, na.rm = TRUE),
           label = rho_winner_lbl,
           hjust = 0, vjust = 1,
           size = 5, color = "black") +
  labs(
    title = paste0("Correlation of HH Score with Stemness"),
    x = "CytoTRACE Stemness Score",
    y = paste0(top_winner, " Module Score")
  ) +
  theme_minimal() +
  scale_color_viridis_d(option = "plasma")

# Calculate Spearman correlation for top loser module
rho_loser <- cor(df_loser$CytoTRACE2_Score, df_loser$Module_Score, method = "spearman")
rho_loser_lbl <- paste0("Spearman ρ = ", round(rho_loser, 2))

# Plot for top loser module with annotation
p_loser <- ggplot(df_loser, aes(x = CytoTRACE2_Score, y = Module_Score, color = Stemness_Group)) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "black") +
  annotate("text",
           x = min(df_loser$CytoTRACE2_Score, na.rm = TRUE),
           y = max(df_loser$Module_Score, na.rm = TRUE),
           label = rho_loser_lbl,
           hjust = 0, vjust = 1,
           size = 5, color = "black") +
  labs(
    title = paste0("Correlation of TGF Beta Score with Stemness"),
    x = "CytoTRACE Stemness Score",
    y = paste0(top_loser, " Module Score")
  ) +
  theme_minimal() +
  scale_color_viridis_d(option = "plasma")

library(patchwork)
p_winner + p_loser


library(Seurat)
library(ggplot2)
library(dplyr)

# Set cluster identities
Idents(sce) <- "seurat_clusters"

# Sort clusters by median CytoTRACE score
# Force cluster order 0–8
cluster_order <- as.character(0:8)

# Apply the sorted order to seurat_clusters
sce$seurat_clusters <- factor(sce$seurat_clusters, levels = cluster_order)

# Use a soft pastel color palette
cluster_colors <- c(
  "0" = "#e41a1c",  # red
  "1" = "#377eb8",  # blue
  "2" = "#4daf4a",  # green
  "3" = "#984ea3",  # purple
  "4" = "#FF7F00",  # orange
  "5" = "#FFFF33",  # yellow
  "6" = "#A65628",  # brown
  "7" = "#F781BF",  # pink
  "8" = "#999999"   # gray
)

# Plot without scatter
VlnPlot(
  sce,
  features = "CytoTRACE2_Score",
  group.by = "seurat_clusters",
  pt.size = 0,  # turn off scatter
  cols = cluster_colors
) +
  ggtitle("CytoTRACE2") +
  theme_minimal(base_size = 14) +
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
  xlab(NULL) +
  ylab("Score")

