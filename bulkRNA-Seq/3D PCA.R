library(DESeq2)
library(ggplot2)
library(plotly)
library(htmlwidgets)
library(alphashape3d)


filepath <- "raw_counts.csv"
count_data <- read.csv(filepath, sep = ";", header = TRUE)

counts <- as.data.frame(count_data[,-1])
rownames(counts) <- count_data[,1]

colnames(counts) <- c("WT1", "WT2", "WT3",
                      "chWT1", "chWT2", "chWT3",
                      "oWT1", "oWT2", "oWT3")


keep_samples <- c("WT1", "WT2", "WT3",
                  "chWT1", "chWT2", "chWT3",
                  "oWT1", "oWT2", "oWT3")
counts <- counts[, keep_samples]

condition <- factor(c(rep("WT", 3), rep("CHONDR_WT", 3), rep("OsteoLAMA5_WT", 3)))
coldata <- data.frame(row.names = colnames(counts), condition)

dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ condition)
normalized_counts <- assay(rlog(dds))

variance_threshold <- 1e-6
variances <- apply(normalized_counts, 1, var)
normalized_counts_filtered <- normalized_counts[variances > variance_threshold, ]


pca_res <- prcomp(t(normalized_counts_filtered), scale. = TRUE)
pca_data <- as.data.frame(pca_res$x)


pca_data$Sample <- colnames(normalized_counts_filtered)
group_mapping <- c(rep("WT", 3), rep("chWT", 3), rep("oWT", 3))
pca_data$Group <- factor(group_mapping, levels = unique(group_mapping))

group_colors <- c("#E41A1C", "#377EB8", "#4DAF4A")


fig <- plot_ly()

for (grp in levels(pca_data$Group)) {
  group_points <- subset(pca_data, Group == grp)
  fig <- fig %>%
    add_markers(
      data = group_points,
      x = ~PC1, y = ~PC2, z = ~PC3,
      color = I(group_colors[which(levels(pca_data$Group) == grp)]),
      name = grp,
      marker = list(size = 6, opacity = 0.8)
    )
}

for (grp in levels(pca_data$Group)) {
  group_points <- subset(pca_data, Group == grp)[, c("PC1", "PC2", "PC3")]
  if (nrow(group_points) == 3) {
    fig <- fig %>%
      add_mesh(
        x = group_points$PC1,
        y = group_points$PC2,
        z = group_points$PC3,
        opacity = 0.2,
        color = I(group_colors[which(levels(pca_data$Group) == grp)]),
        name = paste(grp, "Triangle")
      )
  }
}

fig <- fig %>%
  layout(
    title = list(text = "3D PCA Plot with Group Shapes (WT / chWT / oWT)", font = list(size = 20)),
    scene = list(
      xaxis = list(title = list(text = "PC1", font = list(size = 16))),
      yaxis = list(title = list(text = "PC2", font = list(size = 16))),
      zaxis = list(title = list(text = "PC3", font = list(size = 16)))
    ),
    legend = list(title = list(text = "Groups", font = list(size = 16))),
    font = list(size = 14)
  )

saveWidget(fig, "pca_plot_wt_chwt_owt.html")
