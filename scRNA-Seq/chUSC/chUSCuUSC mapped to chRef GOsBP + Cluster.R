library(Seurat)
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(patchwork)  


merged_sce <- readRDS("usc_mapped_to_cartilage_normal_SCT.rds")


DefaultAssay(merged_sce) <- "SCT"



Idents(merged_sce) <- merged_sce$seurat_clusters
markers <- FindAllMarkers(
  object          = merged_sce,
  assay           = "SCT",
  slot            = "data",
  only.pos        = TRUE,
  min.pct         = 0.25,
  logfc.threshold = 0.25
)




gene2entrez <- bitr(
  unique(markers$gene),
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db
)
markers <- left_join(markers, gene2entrez, by = c("gene" = "SYMBOL")) %>%
  filter(!is.na(ENTREZID))


genes_by_cluster <- split(markers$ENTREZID, markers$cluster)
genes_by_cluster <- lapply(genes_by_cluster, unique)


go_list <- lapply(names(genes_by_cluster), function(cl) {
  ego <- enrichGO(
    gene         = genes_by_cluster[[cl]],
    OrgDb        = org.Hs.eg.db,
    keyType      = "ENTREZID",
    ont          = "BP",
    pAdjustMethod= "BH",
    qvalueCutoff = 0.05,
    readable     = TRUE
  )
  df <- as.data.frame(ego)
  if (nrow(df) > 0) df$cluster <- cl
  df
})
go_df <- bind_rows(go_list)


top_terms <- go_df %>%
  group_by(cluster) %>%
  arrange(p.adjust) %>%
  slice_head(n = 10) %>%
  ungroup()

top_terms_simple <- top_terms %>%
  dplyr::select(cluster, Description, p.adjust, geneID, Count) %>%
  arrange(cluster, p.adjust) %>%
  mutate(p.adjust = signif(p.adjust, 3))  

library(openxlsx)


write.xlsx(top_terms, file = "top10_GO_BP_terms_per_cluster.xlsx")

chondro_terms <- go_df %>%
  filter(grepl("chondro", Description, ignore.case = TRUE)) %>%
  arrange(p.adjust)
print(chondro_terms)


write.xlsx(chondro_terms, file = "chondro_related_GO_terms.xlsx")



top30_markers <- markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC)) %>%
  slice_head(n = 30) %>%
  ungroup()


write.xlsx(top30_markers, file = "top30_markers_per_cluster.xlsx")

