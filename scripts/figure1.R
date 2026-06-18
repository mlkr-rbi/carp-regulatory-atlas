# ============================================================
# AF Sample Catalog – publication-quality bubble plot
# ============================================================
library(ggplot2)
library(forcats)  

# ---- Paths ---------------------------------------------------
wd <- "D:/CarpSeqAnalysis"
setwd(wd)

# ---- Load data --------------------------------------------------
libinfo <- read.csv("AF-Libraries.csv")

stage_levels <- c(
  "Unfertilised eggs", "64-cells", "128-cells", "512-cells", "1K-cells",
  "Sphere", "Dome", "Shield", "Early segmentation", "Mid segmentation",
  "Early pharyngula", "Late pharyngula"
)

technique_levels <- c(
  "RNA-seq", "ATAC-seq", "H3K4me3 ChIP-seq", "H3K27ac ChIP-seq",
  "H3K27me3 ChIP-seq", "CAGE-seq"
)

libinfo$Stage     <- factor(libinfo$Stage, levels = stage_levels)
libinfo$Technique <- factor(libinfo$Technique, levels = technique_levels)

# ---- Labels & colours  ----------

stage_labels <- c(
  "Unfertilised eggs"   = "Unfertilised\neggs",
  "64-cells"            = "64-cells",
  "128-cells"           = "128-cells",
  "512-cells"           = "512-cells",
  "1K-cells"            = "1000-cells",
  "Sphere"              = "Sphere",
  "Dome"                = "Dome",
  "Shield"              = "Shield",
  "Early somitogenesis" = "Early\nsegmentation",
  "Mid somitogenesis"   = "Mid\nsegmentation",
  "Late somitogenesis"  = "Early pharyngula",
  "Prehatch"            = "Late pharyngula"
)

stage_colours <- c(
  "Unfertilised eggs"   = "#B2182B",
  "64-cells"            = "#EF8A62",
  "128-cells"           = "#FFD92F",
  "512-cells"           = "#D6E016",
  "1K-cells"            = "#C5D594",
  "Sphere"              = "#66C24A",
  "Dome"                = "#238443",
  "Shield"              = "#00BFC4",
  "Early segmentation"  = "#A6CEE3",
  "Mid segmentation"    = "#1F78B4",
  "Early pharyngula"    = "#08306B",
  "Late pharyngula"     = "#6B3D2E"
)

technique_labels <- c(
  "RNA-seq"           = "RNA-seq",
  "ATAC-seq"          = "ATAC-seq",
  "H3K4me3 ChIP-seq"  = "H3K4me3\nChIP-seq",
  "H3K27ac ChIP-seq"  = "H3K27ac\nChIP-seq",
  "H3K27me3 ChIP-seq" = "H3K27me3\nChIP-seq",
  "CAGE-seq"          = "CAGE-seq"
)

# ---- Plot ---------------------------------------------------------
p <- ggplot(libinfo, aes(x = fct_rev(Stage), y = Technique)) +
  geom_point(
    aes(size = Number.of.Samples, fill = Stage),
    shape  = 21,
    colour = "grey20",   
    stroke = 0.6,
    alpha  = 0.85
  ) +
  scale_fill_manual(values = stage_colours, guide = "none") +
  scale_x_discrete(labels = stage_labels) +
  scale_y_discrete(labels = technique_labels) +
  scale_size_continuous(
    name   = "Number of\nsamples",
    range  = c(8, 16),
    breaks = sort(unique(libinfo$Number.of.Samples))
  ) +
  coord_flip() +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid      = element_blank(),
    axis.line       = element_line(colour = "black", linewidth = 0.4),
    axis.ticks      = element_line(colour = "black", linewidth = 0.4),
    axis.text.x     = element_text(size = 16, margin = margin(t = 8)),
    axis.text.y     = element_text(size = 13, margin = margin(r = 6)),
    legend.title    = element_text(size = 13, face = "bold"),
    legend.text     = element_text(size = 12),
    legend.position = "right",
    plot.margin     = margin(10, 10, 10, 10)
  )

p

# ---- Save -----------------------------------------------------------

ggsave("AF_Sample_Catalog.pdf",  plot = p, width = 11, height = 8, units = "in")
ggsave("AF_Sample_Catalog.tiff", plot = p, width = 11, height = 8,
       units = "in", dpi = 300, compression = "lzw")