library(readxl)
library(dplyr)
library(ggplot2)
library(grid)  

gf_path <- "chondro_related_GO_terms.xlsx"

go_df <- read_excel(gf_path) %>%
  filter(ID %in% c("GO:0032330", "GO:0002062")) %>%
  mutate(
    cluster     = factor(cluster, levels = sort(unique(cluster))),
    Description = factor(
      Description,
      levels = c("regulation of chondrocyte differentiation","chondrocyte differentiation")
    )
  )


size_breaks <- with(go_df, c(min(Count), median(Count), max(Count)))


p <- ggplot(go_df, aes(x = cluster, y = Description)) +
  geom_point(aes(size = Count, fill = RichFactor),
             shape  = 21,
             color  = "black",    
             stroke = 0.3,       
             alpha  = 0.8) +
  

  geom_text(aes(label = sprintf("FDR=%.2g", p.adjust)),
            color   = "black",
            fontface = "italic",
            size    = 4,
            vjust   = -2) +
  

  scale_size_area(max_size = 12,
                  breaks   = size_breaks,
                  labels   = size_breaks,
                  name     = "Gene Count") +
  

  scale_fill_gradientn(
    colors = c("white","#F66666"),
    name   = "Rich Factor"
  ) +
  

  labs(
    title = "Chondrogenic GO-BP terms",
    x     = NULL,
    y     = NULL
  ) +
  

  theme_minimal(base_size = 14) +
  theme(
    plot.title       = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.text.x      = element_text(size = 14, face = "bold", angle = 45, hjust = 1),
    axis.text.y      = element_text(size = 14, face = "italic"),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank(),
    legend.position  = "bottom",
    legend.box       = "horizontal",
    legend.title     = element_text(size = 14, face = "bold"),
    legend.text      = element_text(size = 12)
  ) +
  

  guides(
    fill = guide_colorbar(
      title.position = "top",
      title.hjust    = 0.5,
      direction      = "horizontal"
    ),
    size = guide_legend(
      title.position = "top",
      title.hjust    = 0.5,
      direction      = "horizontal"
    )
  )

library(stringr)

p +
  scale_y_discrete(
    labels = function(x) str_wrap(x, width = 15)
  )

