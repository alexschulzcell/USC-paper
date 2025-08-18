
library(Seurat)
library(ggplot2)


sce <- readRDS("AS_U_scRNA_seurat_thresholded.rds")


s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes


sce <- CellCycleScoring(
  object = sce,
  s.features = s.genes,
  g2m.features = g2m.genes,
  set.ident = TRUE
)

df <- FetchData(sce, vars = c("seurat_clusters", "Phase"))

library(dplyr)
library(ggplot2)
library(dplyr)


phase_props <- df %>%
  group_by(seurat_clusters, Phase) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(seurat_clusters) %>%
  mutate(prop = count / sum(count) * 100)  
ggplot(phase_props, aes(x = seurat_clusters, y = prop, fill = Phase)) +
  geom_bar(stat = "identity", color = "black") +  
  labs(
    title = "Cell cycle phases",
    x = "Cluster",
    y = "Percentage"
  ) +
  scale_fill_manual(
    values = c("G1" = "#A1D99B", "S" = "#9ECAE1", "G2M" = "#FC9272")
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),  
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.title.x = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12)
  ) +
  ylab("Proportion (%)") +
  xlab(NULL)

