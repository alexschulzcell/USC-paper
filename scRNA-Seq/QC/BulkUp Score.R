library(readxl)
library(dplyr)
library(Seurat)
library(SingleCellExperiment)
library(RColorBrewer)
library(ggplot2)


bulk_de <- read_excel("DESeq2_results_CHONDRvsWT.xlsx")

merged_sce <- readRDS("merged_USC_seurat.rds")


up_bulk_genes <- bulk_de %>%
  filter(padj < 0.01, log2FoldChange > 1) %>%
  pull(gene_symbol) %>%
  na.omit() %>%
  unique()

length(up_bulk_genes)
head(up_bulk_genes)


merged_sce <- AddModuleScore(
  merged_sce,
  features = list(up_bulk_genes),
  name = "BulkUpScore"
)

FeaturePlot(merged_sce, features = "BulkUpScore1", cols = c("lightgrey", "darkorange"))

