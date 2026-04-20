#######################################################################################
#                                       Figure 4                                      #
#######################################################################################
# Version: 3
# Original: 30-Sep-2025
# Updated: 10-Feb-2026
# Context: Create all plots for figure 4
# Update: - Add changes discussed in the last meeting. 
#         - Change order of panels
#         - New names for projections

library(philentropy)
library(readr)
library(tidyverse)
library(readxl)
library(rtracklayer)
library(ggpubr)
library(ggforce)
library(patchwork)
library(genomation)
library(RColorBrewer)
library(EnrichedHeatmap)
library(GenomicRanges)
library(GenomeInfoDb)
library(Biostrings)
library(BSgenome)
library(txdbmaker)
library(BSgenome.Ccarpio.Ensembl.WagV4.0)
library(rGREAT)
library(simplifyEnrichment)
library(clusterProfiler)
library(GO.db)
library(openxlsx)

#load("/home/apardo/Ccarpio/damir_paper/panels_paper/Figure4/Figure4.RData")

plot_path <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure4/plots/v3"

# Fig 4a: projections scheme
# Fig 4b: barplot
# Fig 4c: ATAC heatmaps separately by subgenome
# Fig 4d: JSD heatmap
# Fig 4e: JSD lineplot
# Fig 4f: JSD lineplots and barplots for TSS and enhancers
# Fig 4g: GO plots


## Fig4c --> Mid Somites

# Load data
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/padres_classes.RData") # PADREs assigned to peaks
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/df_proj.RData")
a_peaks_to_b <- import("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/aPeaksToB.bed")
b_peaks_to_a <- import("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/bPeaksToA.bed")
df_proj <- df_proj %>%
            mutate(Geneid = str_replace(Geneid, "Peak_", "Interval_"))

tracks <- import("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/Carp_ATAC_R1_bigwig/Mid_segmentation_R1.mLb.clN.bigWig")

#paper_colors <- c("#33A02C", "#1F78B4",  "#FF7F00", "#6A3D9A")

# Filter PADREs data form Mid somites stage
peak_mat <- padres[["Msomites_10"]] %>%
  as.data.frame() %>%
  filter(subgenome == "A" | subgenome == "B") %>%
  left_join(df_proj[, c("Geneid", "group")], by = "Geneid") %>%
  #filter(group != "Not projected") %>% # Because we will just be working with the projected peaks
  mutate(group = ifelse(group == "Reciprocal overlap", "Homologous PADREs", 
                    ifelse(group == "Projected with overlap", "Homologous PADREs",
                        ifelse(group == "Projected without overlap", "Homologous regions", 
                            ifelse(group == "Not projected", "Singleton PADREs", NA)))),
         group = factor(group, levels = c("Homologous PADREs", "Homologous regions", "Singleton PADREs"))) %>%
    filter(name != "Quies") %>% # Exclude quiescent
  GRanges()

 # Divide by the subgenome

 ## GRange objects with ATAC peak information
  peak_mat_a <- peak_mat %>% #87357
  as.data.frame() %>%
  filter(subgenome == "A") %>%
  GRanges()

  peak_mat_b <- peak_mat %>% #87357
  as.data.frame() %>%
  filter(subgenome == "B") %>%
  GRanges()

padres_stage <- padres[["Msomites_10"]] %>%
    as.data.frame() %>%
    dplyr::select(Geneid, name)

# GRange objects with projections information
df_projA <- df_proj %>% filter(subgenome == "A") # 122002
df_projB <- df_proj %>% filter(subgenome == "B") # 132274

### A ###
  a_proj <- a_peaks_to_b %>% # 61186
    as.data.frame() %>%
    dplyr::rename(Geneid = name) %>%
    left_join(df_projA[, c("Geneid", "group")], by = "Geneid") %>%
    left_join(padres_stage, by = "Geneid") %>%
    mutate(group = ifelse(group == "Reciprocal overlap", "Homologous PADREs", 
                    ifelse(group == "Projected with overlap", "Homologous PADREs",
                        ifelse(group == "Projected without overlap", "Homologous regions", 
                          ifelse(group == "Not projected", "Singleton PADREs", NA)))),
         group = factor(group, levels = c("Homologous PADREs", "Homologous regions", "Singleton PADREs"))) %>%
    filter(name != "Quies") %>% # Exclude quiescent
  GRanges()

# I will add the non-projected in the projection matrix to see them in the heatmap
## selecting non projected A peaks
singletonsA <- peak_mat_a %>% 
  as.data.frame() %>%
  filter(group == "Singleton PADREs") %>%
  GRanges()
## selecting same metacolumns as the projections matrix
score <- rep(0, length(singletonsA)) 
metadata <- mcols(singletonsA)[, c("Geneid", "group", "name")]
metadataA <- cbind(metadata[, c("Geneid")], score, metadata[, c("group", "name")])
colnames(metadataA) <- c("Geneid", "score", "group", "name")
mcols(singletonsA) <- metadataA
## merge GRanges
projAllA <- c(a_proj, singletonsA) #87357

### B ###
  b_proj <- b_peaks_to_a %>% # 66915
    as.data.frame() %>%
    dplyr::rename(Geneid = name) %>%
    left_join(df_projB[, c("Geneid", "group")], by = "Geneid") %>%
    left_join(padres_stage, by = "Geneid") %>%
    mutate(group = ifelse(group == "Reciprocal overlap", "Homologous PADREs", 
                    ifelse(group == "Projected with overlap", "Homologous PADREs",
                        ifelse(group == "Projected without overlap", "Homologous regions", 
                          ifelse(group == "Not projected", "Singleton PADREs", NA)))),
         group = factor(group, levels = c("Homologous PADREs", "Homologous regions", "Singleton PADREs"))) %>%
    filter(name != "Quies") %>% # Exclude quiescent
  GRanges()

# I will add the non-projected in the projection matrix to see them in the heatmap
## selecting non projected B peaks
singletonsB <- peak_mat_b %>% 
  as.data.frame() %>%
  filter(group == "Singleton PADREs") %>%
  GRanges()
## selecting same metacolumns as the projections matrix
score <- rep(0, length(singletonsB)) 
metadata <- mcols(singletonsB)[, c("Geneid", "group", "name")]
metadataB <- cbind(metadata[, c("Geneid")], score, metadata[, c("group", "name")])
colnames(metadataB) <- c("Geneid", "score", "group", "name")
mcols(singletonsB) <- metadataB

## merge GRanges
projAllB <- c(b_proj, singletonsB) #87357

# make sure nrow match
length(peak_mat_a) # 80604
length(projAllA) # 80604
length(peak_mat_b) # 87357
length(projAllB) # 87357


# Create separate tracks for subgenome A and B
sub_genomes <- readxl::read_xlsx("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/CarpChromosomeSubgenomes.xlsx")

tracksA <- tracks[seqnames(tracks) %in% sub_genomes$A_ensembl_id, ]
tracksB <- tracks[seqnames(tracks) %in% sub_genomes$B_ensembl_ID, ]

# Create a function to calculate the Score Matrix
makeScoreMatrix <- function(windowsGR, targetGR) {
  sm <- ScoreMatrixBin(
      windows = as(resize(windowsGR, 4000, fix = "center"), #Resizes each region in windows to be 4,000 bp wide, keeping the original center fixed.
                                              # This means each region is now ±2000 bp from its midpoint 
                                      Class = "GRanges"), 
      target = targetGR,
      weight.col = "score",
      bin.num = 400, # 4000/400 = 10 --> Each window will be divided into 400 equal-width bins of 10 bp
      strand.aware = TRUE
    )
  return(sm)
}

matrixApeaks <- makeScoreMatrix(windowsGR = peak_mat_a, targetGR= tracksA) # scoreMatrix with dims: 80600 400
matrixAproj <- makeScoreMatrix(windowsGR = projAllA, targetGR= tracksB) # scoreMatrix with dims: 80600 400
matrixBpeaks <- makeScoreMatrix(windowsGR = peak_mat_b, targetGR= tracksB) # scoreMatrix with dims: 87350 400
matrixBproj <- makeScoreMatrix(windowsGR = projAllB, targetGR= tracksA) # scoreMatrix with dims: 87347 400

# Group matrices by subgenome to plotpeaks and projections together
matrices_A <- list(matrixApeaks, matrixAproj)
matrices_B <- list(matrixBpeaks, matrixBproj)

matrices_A <- ScoreMatrixList(matrices_A)
matrices_B <- ScoreMatrixList(matrices_B)

matrices_A <- intersectScoreMatrixList(matrices_A)
matrices_B <- intersectScoreMatrixList(matrices_B)

names(matrices_A) <- c("A signal", "B signal")
names(matrices_B) <- c("B signal", "A signal")

# Heatmaps
paper_colors <- c(`Homologous PADREs` = "#33A02C",
                  `Homologous regions` = "#1F78B4", 
                  `Singleton PADREs` =  "#FF7F00")
## multiHeatMatrix reorders the factors based of order of appearence in the data
## If I want to ensure that the order that I want is preserved, I need to apply this function:
fix_group_order <- function(mats, group, levs) {
  group <- factor(group, levels = levs)
  group <- droplevels(group)
  ord <- order(group)
  list(
    mats = lapply(mats, function(m) m[ord, ]),
    group = group[ord]
  )
}

## A
scoreMat_segs_A <- projAllA$group[
  as.integer(rownames(matrices_A[[2]]))
  ]

tmp <- fix_group_order(
  matrices_A,
  scoreMat_segs_A,
  c("Homologous PADREs", "Homologous regions", "Singleton PADREs")
)

matrices_A <- tmp$mats
group <- tmp$group
matrices_A <- ScoreMatrixList(matrices_A)

#plot_name <- "Fig4c_A.pdf"
#pdf(file.path(plot_path, plot_name), height = 3, width = 4)
#multiHeatMatrix(matrices_A, col = brewer.pal(9, "Blues"),
#                xcoords = c(-2000, 2000), group = group,
#                order = FALSE, group.col = paper_colors,
#                cex.lab = .5, cex.axis = .5, cex.legend = .5,
#                winsorize = c(0, 99), common.scale = TRUE)
#
#dev.off()

# Fig4c_A with gap before Singleton PADREs and black line between the first two groups
homPADREs_idx  <- which(group == "Homologous PADREs")
homRegions_idx <- which(group == "Homologous regions")
singleton_idx  <- which(group == "Singleton PADREs")

n_line <- max(5,  round(length(group) * 0.002))  # thin black line between groups 1 and 2
n_gap  <- max(200, round(length(group) * 0.05))   # wider white gap before Singleton PADREs

sep_line <- matrix(NA_real_, nrow = n_line, ncol = ncol(matrices_A[[1]]))
sep_gap  <- matrix(NA_real_, nrow = n_gap,  ncol = ncol(matrices_A[[1]]))

mat_list_v2 <- lapply(matrices_A, function(m) {
  new_mat <- rbind(as.matrix(m)[homPADREs_idx, ],
                   sep_line,
                   as.matrix(m)[homRegions_idx, ],
                   sep_gap,
                   as.matrix(m)[singleton_idx, ])
  new("ScoreMatrix", new_mat)
})
names(mat_list_v2) <- names(matrices_A)
class(mat_list_v2) <- "ScoreMatrixList"
matrices_A_v2 <- mat_list_v2

group_v2 <- factor(
  c(rep("Homologous PADREs",  length(homPADREs_idx)),
    rep("line",               n_line),
    rep("Homologous regions", length(homRegions_idx)),
    rep("gap",                n_gap),
    rep("Singleton PADREs",   length(singleton_idx))),
  levels = c("Homologous PADREs", "line", "Homologous regions", "gap", "Singleton PADREs")
)

paper_colors_v2 <- c(`Homologous PADREs`  = "#33A02C",
                     `line`               = "black",
                     `Homologous regions` = "#1F78B4",
                     `gap`                = "white",
                     `Singleton PADREs`   = "#FF7F00")

plot_name <- "Fig4c_A_v2.pdf"
pdf(file.path(plot_path, plot_name), height = 3, width = 4)
multiHeatMatrix(matrices_A_v2, col = brewer.pal(9, "Blues"),
                xcoords = c(-2000, 2000), group = group_v2,
                order = FALSE, group.col = paper_colors_v2,
                cex.lab = .5, cex.axis = .5, cex.legend = .5,
                winsorize = c(0, 99), common.scale = TRUE)
dev.off()

names(matrices_A_v2) <- rep("", length(matrices_A_v2))
plot_name <- "Fig4c_A_v2NoTitle.pdf"
pdf(file.path(plot_path, plot_name), height = 3, width = 4)
multiHeatMatrix(matrices_A_v2, col = brewer.pal(9, "Blues"),
                xcoords = c(-2000, 2000), group = group_v2,
                order = FALSE, group.col = paper_colors_v2,
                cex.lab = .5, cex.axis = .5, cex.legend = .5,
                winsorize = c(0, 99), common.scale = TRUE)
dev.off()

# Convert PDF → SVG via system command:
#pdf_path <- file.path(plot_path, "Fig4c_A_v2.pdf")
#svg_path <- file.path(plot_path, "Fig4c_A_v2.svg")
#system(paste("pdf2svg", shQuote(pdf_path), shQuote(svg_path)))
#system(paste("pdftocairo -svg", shQuote(pdf_path), shQuote(svg_path)))
#
#
#plot_name2 <- "Fig4c_A_v2.svg"
#svg(file.path(plot_path, plot_name2), height = 3, width = 4)
#multiHeatMatrix(matrices_A_v2, col = brewer.pal(9, "Blues"),
#                xcoords = c(-2000, 2000), group = group_v2,
#                order = FALSE, group.col = paper_colors_v2,
#                cex.lab = .5, cex.axis = .5, cex.legend = .5,
#                winsorize = c(0, 99), common.scale = TRUE)
#
#dev.off()

# Score plot
position_values <- seq(-2000, 2000, length.out = ncol(matrices_A[[1]])) # Positions
groups <- levels(group) # Group names
n_matrices <- length(matrices_A)

#httpgd::hgd()
pdf(file.path(plot_path, "Fig4c_Ascoreplot.pdf"), height = 2.750, width = 6.463)  # wider if multiple plots

# Set up plotting grid: 1 row, n_matrices columns
par(mfrow = c(1, n_matrices), mar = c(4, 4, 2, 1))  # adjust margins if needed

colors <- paper_colors

# Loop over matrices and plot separately
for (i in seq_along(matrices_A)) {
  mat <- matrices_A[[i]]
  
  # Create empty plot for this matrix
  plot(NULL,
       xlim = range(position_values),
       ylim = c(0, 0.8),
       xlab = "Position relative to center",
       ylab = "Average signal",
       cex.lab = 0.7,
       main = names(matrices_A)[i])  # title for each subplot

  # Plot lines for each group
  for (g in seq_along(groups)) {
    avg_values <- colMeans(mat[group == groups[g], , drop = FALSE], na.rm = TRUE)
    q99 <- quantile(avg_values, 0.99)
    avg_values[avg_values > q99] <- q99
    lines(position_values, avg_values,
          col = colors[g],
          lwd = 1)
  }

  # Add legend inside each plot
  legend("topright",
         legend = groups,
         col = colors,
         lty = 1,
         lwd = 1,
         cex = 0.5,
         bty = "n")
}

dev.off()



 ## Subgenome B
scoreMat_segs_B <- projAllB$group[
  as.integer(rownames(matrices_B[[2]]))
  ]
  
tmp <- fix_group_order(
  matrices_B,
  scoreMat_segs_B,
  c("Homologous PADREs", "Homologous regions", "Singleton PADREs")
)

matrices_B <- tmp$mats
group <- tmp$group
matrices_B <- ScoreMatrixList(matrices_B)

#plot_name <- "Fig4c_B.pdf"
#pdf(file.path(plot_path, plot_name), height = 3, width = 4)
#multiHeatMatrix(matrices_B, col = brewer.pal(9, "Blues"),
#                xcoords = c(-2000, 2000), group = group,
#                order = FALSE, group.col = paper_colors,
#                cex.lab = .5, cex.axis = .5, cex.legend = .5,
#                winsorize = c(0, 99), common.scale = TRUE)
#
#dev.off()

# Fig4c_B with gap before Singleton PADREs and black line between the first two groups
homPADREs_idx  <- which(group == "Homologous PADREs")
homRegions_idx <- which(group == "Homologous regions")
singleton_idx  <- which(group == "Singleton PADREs")

n_line <- max(5,  round(length(group) * 0.002))  # thin black line between groups 1 and 2
n_gap  <- max(200, round(length(group) * 0.05))   # wider white gap before Singleton PADREs

sep_line <- matrix(NA_real_, nrow = n_line, ncol = ncol(matrices_B[[1]]))
sep_gap  <- matrix(NA_real_, nrow = n_gap,  ncol = ncol(matrices_B[[1]]))

mat_list_v2 <- lapply(matrices_B, function(m) {
  new_mat <- rbind(as.matrix(m)[homPADREs_idx, ],
                   sep_line,
                   as.matrix(m)[homRegions_idx, ],
                   sep_gap,
                   as.matrix(m)[singleton_idx, ])
  new("ScoreMatrix", new_mat)
})
names(mat_list_v2) <- names(matrices_B)
class(mat_list_v2) <- "ScoreMatrixList"
matrices_B_v2 <- mat_list_v2

group_v2 <- factor(
  c(rep("Homologous PADREs",  length(homPADREs_idx)),
    rep("line",               n_line),
    rep("Homologous regions", length(homRegions_idx)),
    rep("gap",                n_gap),
    rep("Singleton PADREs",   length(singleton_idx))),
  levels = c("Homologous PADREs", "line", "Homologous regions", "gap", "Singleton PADREs")
)

paper_colors_v2 <- c(`Homologous PADREs`  = "#33A02C",
                     `line`               = "black",
                     `Homologous regions` = "#1F78B4",
                     `gap`                = "white",
                     `Singleton PADREs`   = "#FF7F00")

plot_name <- "Fig4c_B_v2.pdf"
pdf(file.path(plot_path, plot_name), height = 3, width = 4)
multiHeatMatrix(matrices_B_v2, col = brewer.pal(9, "Blues"),
                xcoords = c(-2000, 2000), group = group_v2,
                order = FALSE, group.col = paper_colors_v2,
                cex.lab = .5, cex.axis = .5, cex.legend = .5,
                winsorize = c(0, 99), common.scale = TRUE)

dev.off()

names(matrices_B_v2) <- rep("", length(matrices_B_v2))
plot_name <- "Fig4c_B_v2NoTitle.pdf"
pdf(file.path(plot_path, plot_name), height = 3, width = 4)
multiHeatMatrix(matrices_B_v2, col = brewer.pal(9, "Blues"),
                xcoords = c(-2000, 2000), group = group_v2,
                order = FALSE, group.col = paper_colors_v2,
                cex.lab = .5, cex.axis = .5, cex.legend = .5,
                winsorize = c(0, 99), common.scale = TRUE)
dev.off()

# Score plot
position_values <- seq(-2000, 2000, length.out = ncol(matrices_B[[1]])) # Positions
groups <- levels(group) # Group names
n_matrices <- length(matrices_B)

#httpgd::hgd()
pdf(file.path(plot_path, "Fig4c_Bscoreplot.pdf"), height = 2.750, width = 6.463)  # wider if multiple plots

# Set up plotting grid: 1 row, n_matrices columns
par(mfrow = c(1, n_matrices), mar = c(4, 4, 2, 1))  # adjust margins if needed

colors <- paper_colors

# Loop over matrices and plot separately
for (i in seq_along(matrices_B)) {
  mat <- matrices_B[[i]]
  
  # Create empty plot for this matrix
  plot(NULL,
       xlim = range(position_values),
       ylim = c(0, 0.8),
       xlab = "Position relative to center",
       ylab = "Average signal",
       cex.lab = 0.7,
       main = names(matrices_B)[i])  # title for each subplot

  # Plot lines for each group
  for (g in seq_along(groups)) {
    avg_values <- colMeans(mat[group == groups[g], , drop = FALSE], na.rm = TRUE)
    q99 <- quantile(avg_values, 0.99)
    avg_values[avg_values > q99] <- q99
    lines(position_values, avg_values,
          col = colors[g],
          lwd = 1) 
  }

  # Add legend inside each plot
  legend("topright",
         legend = groups,
         col = colors,
         lty = 1,
         lwd = 1,
         cex = 0.5,
         bty = "n")
}

dev.off()


## Figure 4F: enhancer-tss line and barplots
# Load data
mirror_data_enh <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/edgeR/output_data/v2/mirror_data_enh.rds")
mirror_data_tss <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/edgeR/output_data/v2/mirror_data_tss.rds")

# Prepare df for plotting 

## Enhancers
enh_de_genome <- mirror_data_enh %>%
  group_by(stage, subgenome, category) %>%
  dplyr::summarise(N = dplyr::n()) %>%
  ungroup() %>%
  mutate(flag = paste0(stage, "_", subgenome))
 
enh_genome <- enh_de_genome %>%
  group_by(stage, subgenome) %>%
  summarise(N_total = sum(N)) %>%
  ungroup()%>%
  mutate(flag = paste0(stage, "_", subgenome))
 
enh_perc <- enh_de_genome %>%
  left_join(enh_genome[, c("flag", "N_total")], by = "flag") %>%
  mutate(perc = as.numeric(round(N/N_total*100, 1))) %>%
  filter(category == "Less accessible chrom")

## Promoters
tss_de_genome <- mirror_data_tss %>%
  group_by(stage, subgenome, category) %>%
  dplyr::summarise(N = dplyr::n()) %>%
  ungroup() %>%
  mutate(flag = paste0(stage, "_", subgenome))
 
tss_genome <- tss_de_genome %>%
  group_by(stage, subgenome) %>%
  summarise(N_total = sum(N)) %>%
  ungroup()%>%
  mutate(flag = paste0(stage, "_", subgenome))
 
tss_perc <- tss_de_genome %>%
  left_join(tss_genome[, c("flag", "N_total")], by = "flag") %>%
  mutate(perc = as.numeric(round(N/N_total*100, 1))) %>%
  filter(category == "Less accessible chrom")

 
# Ensure consistent ordering for all plots
#levels_order <- rev(unique(enh_genome$stage))  # reverse for flipped barplot
levels_order <- (unique(enh_genome$stage)) 

enh_perc$stage <- factor(enh_perc$stage, levels = levels_order)
tss_perc$stage <- factor(tss_perc$stage, levels = levels_order)
enh_perc$subgenome <- factor(enh_perc$subgenome, levels = c("A", "B"))
tss_perc$subgenome <- factor(tss_perc$subgenome, levels = c("A", "B"))


levels(enh_perc$stage) <- c("LB", "GA", "ES", "MS", "LS", "PH")
levels(tss_perc$stage) <- c("LB", "GA", "ES", "MS", "LS", "PH")


# Plot it in four plots --> pA: barplot enh (up-right), pB: lineplot enh (up-left), pC: barplot tss (bottom-right), pD: lineplot tss (bottom-left)

pA <- ggplot(enh_perc)+ 
  geom_bar(stat = "identity", position = "dodge", alpha = 0.8, width = 0.7,
           aes(x = stage, y = N_total, fill = subgenome)) +
  theme_classic() +
  theme(axis.title.y = element_blank(),
        #axis.text.y = element_blank(),
        #axis.ticks.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        plot.title = element_blank(),
        legend.position = "none") +
        #plot.margin = margin(5, 5, 5, 0.5)) +
  #labs(y = "% projected peaks with less accessible chromatin")+
  scale_fill_manual(values = c(
      "A" = "#a18eb0ff",
      "B" = "#88b4aaff"
    ))+
    scale_y_continuous(limits = c(0, 15000), 
                     breaks = seq(0,15000, by = 5000))


pB <- ggplot(enh_perc)+ 
  geom_area(data = subset(enh_perc, subgenome == "B"),
            aes(x = stage, y = perc, fill = "B", group = 1), alpha = 0.5) +
  geom_area(data = subset(enh_perc, subgenome == "A"),
            aes(x = stage, y = perc, fill = "A", group = 1), alpha = 0.5) +
  theme_classic() +
  theme(axis.title.y = element_blank(),
        #axis.text.y = element_blank(),
        #axis.ticks.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        plot.title = element_blank(),
        legend.position = "none") +
  #labs(title = "Enhancers",
  #     y = "Total number of projected peaks")+
  scale_fill_manual(values = c(
      "A" = "#a18eb0ff",
      "B" = "#88b4aaff"
    ))+
  scale_y_continuous(labels = abs, 
                     limits = c(0, 15), 
                     breaks=seq(0, 15, by = 5)) # add this for v3

pC <- ggplot(tss_perc)+ 
  geom_bar(stat = "identity", position = "dodge", alpha = 0.8, width = 0.7,
           aes(x = stage, y = N_total, fill = subgenome)) +
  theme_classic() +
  theme(axis.title.y = element_blank(),
        #axis.text.y = element_blank(),
        #axis.ticks.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        #plot.title = element_text(size = 15),
        plot.title = element_blank(),
        legend.position = "none") +
        #plot.margin = margin(5, 5, 5, 0.5)) +
  #labs(title = "TSS",
  #   y = "% projected peaks with less accessible chromatin")+
  scale_fill_manual(values = c(
      "A" = "#a18eb0ff",
      "B" = "#88b4aaff"
    ))+
    scale_y_continuous(limits = c(0, 15000), 
                       breaks = seq(0,15000, by = 5000))

pD <- ggplot(tss_perc)+ 
  geom_area(data = subset(tss_perc, subgenome == "B"),
            aes(x = stage, y = perc, fill = "B", group = 1), alpha = 0.5) +
  geom_area(data = subset(tss_perc, subgenome == "A"),
            aes(x = stage, y = perc, fill = "A", group = 1), alpha = 0.5) +
  theme_classic() +
  theme(axis.title.y = element_blank(),
        #axis.text.y = element_blank(),
        #axis.ticks.y = element_blank(),
        axis.title.x = element_blank(),
        #
        axis.text.x = element_blank(),
        plot.title = element_blank(),
        legend.position = "none") +
  #labs(title = "TSS",
  #     y = "Total number of projected peaks")+
  scale_fill_manual(values = c(
      "A" = "#a18eb0ff",
      "B" = "#88b4aaff"
    ))+
  scale_y_continuous(labels = abs, 
                     limits = c(0, 15), 
                     breaks=seq(0, 15, by = 5)) # Add this for v3


#pdf(file.path(plot_path, "Figure4f.pdf"), height = 3.278, width = 6.921) # line plot axis on the left 
#(pB + pA + pD + pC) +
#  plot_layout(ncol = 2, widths = c(1, 1, 1, 1), axes = "collect", axis_titles = "collect", guides = "collect")
#dev.off()

pdf(file.path(plot_path, "Figure4f_v2.pdf"), height = 6, width = 3.5) # line plot axis on the left 
(pC + pD + pA + pB) +
  plot_layout(ncol = 1, axis_titles = "collect", guides = "collect", heights = rep(0.8, 4))
dev.off()

## Data for the following Figures

# Subgenomes
sub_genomes <- readxl::read_xlsx("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/CarpChromosomeSubgenomes.xlsx")

stage_names = c("EnhA", "OpenChr", "TssA1", "TssA2", "TssFlank2",
                "TssFlank1", "Bival", "PrC", "Quies", "EnhFlank")
names(stage_names) <- as.character(1:10)

# Upload ChromHMM data
chromHMM_files <- list.files("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/carpChromHMM/Feb25_analysis_with_selected_bam_files/", 
                             pattern = "_dense\\.bed", full.names = TRUE)

chromHMM_segs <- lapply(chromHMM_files, import)
names(chromHMM_segs) <- sapply(chromHMM_segs, function(x) x@trackLine@name)

# Peaks
stage_expression <- read_tsv(
  "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/consensus_padresPermissive.featureCounts.txt", comment = "#") 

determine_subgenome <- function(x){
  tmp <- x
  A_idx <- which(x %in% sub_genomes$A_ensembl_id)
  B_idx <- which(x %in% sub_genomes$B_ensembl_ID)
  tmp[A_idx] <- "A"
  tmp[B_idx] <- "B"
  tmp[-c(A_idx, B_idx)] <- NA
  tmp
}

stage_expression_subgenome <- stage_expression %>%
  mutate(subgenome = determine_subgenome(Chr) )

peaks <- makeGRangesFromDataFrame(stage_expression_subgenome, 
                                  keep.extra.columns = T)


chromHMMSegmentsList <- lapply(chromHMM_segs, function(x) split(x, x$name))
chromHMMSegmentsList <- lapply(chromHMMSegmentsList, 
                               function(x){
                                 x[names(x)[c(10, 9, 8, 3, 2, 1, 7, 6, 4, 5)]]
                                 })


fWrap <-  function(peaks, segments){
  function(x, y){
    x[ peaks %over% segments[[y]] ] <- y
    x
  }
}

padres <- lapply(names(chromHMMSegmentsList), 
                        function(nm) {
                          purrr::reduce(names(
                            chromHMMSegmentsList[[nm]]),
                            fWrap(peaks, 
                                  chromHMMSegmentsList[[nm]]), 
                            .init = vector(mode = "character",
                                           length = 
                                             length(peaks)))
                        })
names(padres) <- names(chromHMMSegmentsList)

padres <- lapply(padres, function(x){
  tmp <- peaks
  tmp$name <- as.vector(stage_names[x])
  tmp
})

a_peaks <- padres$Dome_10[which(padres$Dome_10$subgenome == "A")] # 122002
b_peaks <- padres$Dome_10[which(padres$Dome_10$subgenome == "B")] # 132274


## Figure 4e
# Sum replicates
peak_meta <- as_tibble(mcols(peaks)) # Convert GRanges metadata to a tibble

long_counts <- peak_meta %>% # Pivot longer to get replicate columns in long format
  pivot_longer(
    cols = matches("_R[1-3]"),
    names_to = "sample",
    values_to = "count"
  ) %>%
  mutate(stage = str_remove(sample, "_R[1-3]"))

stage_totals <- long_counts %>% # Summarize counts per stage per peak
  group_by(Geneid, stage) %>%
  summarise(stage_total = sum(count, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = stage, values_from = stage_total, names_glue = "{stage}_total")

new_meta <- peak_meta %>% inner_join(stage_totals, by = "Geneid") # Join new totals back to original metadata

mcols(peaks) <- new_meta # Update the GRanges object

# Calculate peaks tpm
cre_sizes <- peaks$Length 

tpm <- function(x){
  factor <- x / cre_sizes
  (factor / sum(factor)) * 1000000
}

tpm_peaks <- peaks %>% as.data.frame() %>% mutate(across(contains("total"), ~ tpm(.x)))
fe_peaks <- tpm_peaks %>% mutate(across(contains("total"), ~ .x / mean(.x))) # Divide by mean to have relative ratio?

# Prepare JSD matrix
rownames(fe_peaks) <- fe_peaks$Geneid
total_tpm <- fe_peaks %>% select(contains("total"))
colnames(total_tpm)[1:ncol(total_tpm)] <- sub("\\.mLb.*", "", colnames(total_tpm))


# Prepare projections counts 
atac_proj <- read_tsv("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/consensus_projections_merged.featureCounts.txt", comment = "#") # Peaks with open chromatin

enumerated_stages <- paste0(c("03_", "02_", "01_", "05_", "04_", "06_") ,
                                             str_remove(basename( #basename takes just the filename from a path
                                               colnames(atac_proj)[7:12]), "_merged.bam"))
enumerated_stages

colnames(atac_proj)[7:12] <- enumerated_stages
atac_proj <- relocate(atac_proj, 
                             c(colnames(atac_proj)[1:6], sort(enumerated_stages))) # change column order

nrow(atac_proj) # this is the number of PADREs found in C.carpio. Either genome A or B--> 190212

atac_proj_subgenome <- atac_proj %>%
  mutate(subgenome = determine_subgenome(Chr) ) #same nrow as stage_expression. Here we are just adding info about in which subgenome from ensmbl is found

projections <- makeGRangesFromDataFrame(atac_proj_subgenome, 
                                  keep.extra.columns = T)

chromHMMSegmentsList <- lapply(chromHMM_segs, function(x) split(x, x$name))
chromHMMSegmentsList <- lapply(chromHMMSegmentsList, 
                               function(x){
                                 x[names(x)[c(10, 9, 8, 3, 2, 1, 7, 6, 4, 5)]]
                                 })


fWrap <-  function(peaks, segments){
  function(x, y){
    x[ peaks %over% segments[[y]] ] <- y
    x
  }
}
padres_proj <- lapply(names(chromHMMSegmentsList), 
                        function(nm) {
                          purrr::reduce(names(
                            chromHMMSegmentsList[[nm]]),
                            fWrap(projections, 
                                  chromHMMSegmentsList[[nm]]), 
                            .init = vector(mode = "character",
                                           length = 
                                             length(projections)))
                        })
names(padres_proj) <- names(chromHMMSegmentsList)

padres_proj <- lapply(padres_proj, function(x){
  tmp <- projections
  tmp$name <- as.vector(stage_names[x])
  tmp
})


a_proj <- padres_proj$Dome_10[which(padres_proj$Dome_10$subgenome == "A")] # 99369
b_proj <- padres_proj$Dome_10[which(padres_proj$Dome_10$subgenome == "B")] # 90843

# Calculate projections tpm
cre_sizes <- projections$Length 

tpm <- function(x){
  factor <- x / cre_sizes
  (factor / sum(factor)) * 1000000
}

tpm_projections <- projections %>% as.data.frame() %>% mutate(across(c(8:13), ~ tpm(.x)))
fe_projections <- tpm_projections %>% mutate(across(c(8:13), ~ .x / mean(.x))) # Divide by mean to have relative ratio?


# Prepare JSD matrix
rownames(fe_projections) <- fe_projections$Geneid
total_proj_tpm <- fe_projections %>% select(contains("X"))

# Rearrange order peak columns
total_tpm <- total_tpm %>%
  select(Late_blastula, Gastrula, Early_segmentation,
         Mid_segmentation, Late_segmentation, Prehatching)

# Use the same names and order in all data
ordered_stages <- c("Dome", "Shield", "Esomites", "Msomites", "Lsomites", "PreHatch")
colnames(total_tpm) <- ordered_stages
ordered_padres <- list(Dome = padres[["Dome_10"]],
                       Shield = padres[["Shield_10"]],
                       Esomites = padres[["Esomites_10"]],
                       Msomites = padres[["Msomites_10"]],
                       Lsomites = padres[["Lsomites_10"]],
                       PreHatch = padres[["PreHatch_10"]])

colnames(total_proj_tpm) <- ordered_stages
ordered_padres_proj <- list(Dome = padres_proj[["Dome_10"]],
                            Shield = padres_proj[["Shield_10"]],
                            Esomites = padres_proj[["Esomites_10"]],
                            Msomites = padres_proj[["Msomites_10"]],
                            Lsomites = padres_proj[["Lsomites_10"]],
                            PreHatch = padres_proj[["PreHatch_10"]])



# JSD plot by genome and enh/tss
jsd_subgenome_list <- lapply(names(ordered_padres), function(stage) {

  # Select padres from each stage
  peaks_stage <- ordered_padres[[stage]]
  proj_stage <- ordered_padres_proj[[stage]]

  # Filter peaks that are enhancers in this stage and that have a projection in the other subgenome
  padres_enh_A <- peaks_stage %>%
    as.data.frame() %>%
    filter(Geneid %in% proj_stage$Geneid) %>%
    filter(name == "EnhA") %>%
    filter(subgenome == "A")

    padres_enh_B <- peaks_stage %>%
    as.data.frame() %>%
    filter(Geneid %in% proj_stage$Geneid) %>%
    filter(name == "EnhA") %>%
    filter(subgenome == "B")

  # Filter peaks that are promoters in this stage and that have a projection in the other subgenome
  padres_tss_A <- peaks_stage %>%
    as.data.frame() %>%
    filter(Geneid %in% proj_stage$Geneid) %>%
    filter(name == "TssA1" | name == "TssA2") %>%
    filter(subgenome == "A")

    padres_tss_B <- peaks_stage %>%
    as.data.frame() %>%
    filter(Geneid %in% proj_stage$Geneid) %>%
    filter(name == "TssA1" | name == "TssA2") %>%
    filter(subgenome == "B")

  # Filter the selected peaks in the tpm matrix
  tpm_enh_A <- total_tpm %>%
    mutate(Geneid = rownames(.)) %>%
    filter(Geneid %in% padres_enh_A$Geneid)

  tpm_enh_A <- tpm_enh_A[, stage]

  tpm_enh_B <- total_tpm %>%
    mutate(Geneid = rownames(.)) %>%
    filter(Geneid %in% padres_enh_B$Geneid)

  tpm_enh_B <- tpm_enh_B[, stage]

  tpm_tss_A <- total_tpm %>%
    mutate(Geneid = rownames(.)) %>%
    filter(Geneid %in% padres_tss_A$Geneid)
  tpm_tss_A <- tpm_tss_A[, stage]

  tpm_tss_B <- total_tpm %>%
    mutate(Geneid = rownames(.)) %>%
    filter(Geneid %in% padres_tss_B$Geneid)
  tpm_tss_B <- tpm_tss_B[, stage]

  # Filter the corresponding projections in the tpm matrix
  tpm_enh_proj_A <- total_proj_tpm %>%
    mutate(Geneid = rownames(.)) %>%
    filter(Geneid %in% padres_enh_A$Geneid)

  tpm_enh_proj_A <- tpm_enh_proj_A[, stage]

  tpm_enh_proj_B <- total_proj_tpm %>%
    mutate(Geneid = rownames(.)) %>%
    filter(Geneid %in% padres_enh_B$Geneid)

  tpm_enh_proj_B <- tpm_enh_proj_B[, stage]

  tpm_tss_proj_A <- total_proj_tpm %>%
    mutate(Geneid = rownames(.)) %>%
    filter(Geneid %in% padres_tss_A$Geneid)

  tpm_tss_proj_A <- tpm_tss_proj_A[,  stage]

  tpm_tss_proj_B <- total_proj_tpm %>%
    mutate(Geneid = rownames(.)) %>%
    filter(Geneid %in% padres_tss_B$Geneid)

  tpm_tss_proj_B <- tpm_tss_proj_B[,  stage]

  # Create a matrix for enhancers and another for promoters
  enh_A <- rbind(tpm_enh_A, tpm_enh_proj_A)
  enh_B <- rbind(tpm_enh_B, tpm_enh_proj_B)
  tss_A <- rbind(tpm_tss_A, tpm_tss_proj_A)
  tss_B <- rbind(tpm_tss_B, tpm_tss_proj_B)


  # Compute JSD
  jsd_enh_A <- JSD(enh_A, est.prob = "empirical")
  jsd_enh_B <- JSD(enh_B, est.prob = "empirical")
  jsd_tss_A <- JSD(tss_A, est.prob = "empirical")
  jsd_tss_B <- JSD(tss_B, est.prob = "empirical")

  # Put all results in a data frame to use later
  jsd_padres_matrix <- data.frame(stage = rep(stage, 2), subgenome = c("A", "B"),  
                                  enh = c(jsd_enh_A, jsd_enh_B), tss = c(jsd_tss_A, jsd_tss_B))

  # Save results
  return(jsd_padres_matrix)
})

jsd_matrix_subgenome <- do.call(rbind, jsd_subgenome_list)
jsd_matrix_subgenome$stage <- factor(jsd_matrix_subgenome$stage, levels = unique(jsd_matrix_subgenome$stage))

jsd_matrix_subgenome_long <- jsd_matrix_subgenome %>%
  pivot_longer(enh:tss, names_to = "PADRE") %>%
  mutate(subgenome_padre = paste0(subgenome, "_", PADRE))

levels(jsd_matrix_subgenome_long$stage) <- c("LB", "GA", "ES", "MS", "LS", "PH") # Added for v2


pdf(file.path(plot_path, "Figure4e.pdf"), height = 3.117, width = 4.417)
jsd_matrix_subgenome_long %>%
  ggplot( aes(x=stage, y=value, group = subgenome_padre, color = subgenome, linetype = PADRE)) +
    geom_line(linewidth = 1.5) +
    geom_point(size = 2)+
    scale_color_manual(
    values = c(
      "A" = "#9b7cb5ff",
      "B" = "#69b3a2"
    ),
    name = "Subgenome"
  ) +
    theme_classic()+
    labs(x = NULL, y = NULL, title = "JSD between peaks and projections across stages") +
    theme(axis.ticks.x = element_line(), 
          axis.ticks.y = element_line(), 
          legend.position = "none",
          #panel.grid = element_blank(),
          #axis.line = element_line(color = "black"),
          plot.title = element_text(size = 9)
  )+
    scale_y_continuous(expand = c(0, 0), limits = c(0, max(c(max(jsd_matrix_subgenome$tss), max(jsd_matrix_subgenome$enh)))*1.1))
  dev.off() 

pdf(file.path(plot_path, "Figure4e_legend.pdf"), height = 3.117, width = 4.417)
jsd_matrix_subgenome_long %>%
  ggplot( aes(x=stage, y=value, group = subgenome_padre, color = subgenome, linetype = PADRE)) +
    geom_line(linewidth = 1.5) +
    geom_point(size = 2)+
    scale_color_manual(
    values = c(
      "A" = "#9b7cb5ff",
      "B" = "#69b3a2"
    ),
    name = "Subgenome"
  ) +
    theme_classic()+
    labs(x = NULL, y = NULL, title = "JSD between peaks and projections across stages") +
    theme(axis.ticks.x = element_line(), 
          axis.ticks.y = element_line(), 
          #legend.position = "none",
          #panel.grid = element_blank(),
          #axis.line = element_line(color = "black"),
          plot.title = element_text(size = 9)
  )+
    scale_y_continuous(expand = c(0, 0), limits = c(0, max(c(max(jsd_matrix_subgenome$tss), max(jsd_matrix_subgenome$enh)))*1.1))
dev.off() 


# Figure 4d

# Select just peaks that have projections
total_tpm_filtered <- total_tpm[rownames(total_proj_tpm), ]

# Prepare JSD matrix
t_total_tpm_filtered <- t(as.matrix(total_tpm_filtered)) # Transpose peaks matrix
t_total_proj_tpm <- t(as.matrix(total_proj_tpm)) # Transpose projection matrix
rownames(t_total_tpm_filtered) <- paste0("peak_", rownames(t_total_tpm_filtered)) # Add peak label in rownames
rownames(t_total_proj_tpm) <- paste0("proj_", rownames(t_total_proj_tpm)) # Add proj label in rownames

t_total_pp <- rbind(t_total_tpm_filtered, t_total_proj_tpm) # bind both matrices

# Compute JSD
jsd_div_pp <- JSD(t_total_pp, est.prob = "empirical") # Rows need to sum 1. We can do it manually and use "est.prob = NULL" or just use our counts and use "est.prob = empirical", which divides the counts by rowSums internally

colnames(jsd_div_pp) <- c(rownames(t_total_tpm_filtered), rownames(t_total_proj_tpm))
rownames(jsd_div_pp) <- c(rownames(t_total_tpm_filtered), rownames(t_total_proj_tpm))

# Convert to long format
jsd_pp_long <- as.data.frame(as.table(as.matrix(jsd_div_pp)))

# Filter out rows showing diverenge between peaks-peaks or proj-proj
jsd_pp_filtered <- jsd_pp_long %>%
  mutate(out = ifelse(str_detect(Var1, "peak") & str_detect(Var2, "peak"), 1,
                  ifelse(str_detect(Var1, "proj") & str_detect(Var2, "proj"), 1, 0))) %>%
  filter(out == 0) %>%
  select(-out) %>%
  mutate(Var1 = as.character(Var1),
         Var2 = as.character(Var2),
         flag = ifelse(Var1 < Var2, paste0(Var1, "_", Var2), paste0(Var2, "_", Var1))) %>%
  distinct(flag, .keep_all = TRUE) %>%
  select(-flag) %>%
  mutate(
    Projections = str_replace(Var1, "proj_", ""),
    Peaks = str_replace(Var2, "peak_", ""),
    JSD = Freq
  )%>%
  select(Projections, Peaks, JSD)
  
  jsd_pp_filtered <- jsd_pp_filtered %>%
  mutate(Projections = factor(Projections, levels = unique(jsd_pp_filtered$Projections)),
         Peaks = factor(Peaks, levels = unique(jsd_pp_filtered$Peaks)))
  
levels(jsd_pp_filtered$Projections) <- c("LB", "GA", "ES", "MS", "LS", "PH") # Added for v2
levels(jsd_pp_filtered$Peaks) <- c("LB", "GA", "ES", "MS", "LS", "PH") # Added for v2v

# Plot with ggplot
pdf(file.path(plot_path, "Figure4d.pdf"), height = 3, width = 4)
ggplot(jsd_pp_filtered, aes(x = Peaks, y = Projections, fill = JSD)) +
  geom_tile(color = "black", linewidth = 0.3) +
  scale_fill_gradient2(
    low = "#b2182b", mid = "#f7f7f7", high = "#2166ac",
    midpoint = mean(jsd_pp_filtered$JSD),
    name = "Jensen-Shannon distance"
  ) +
  coord_fixed() +
  theme_minimal() +
  labs(x = "Peaks", y = "Projections", title = "JSD Between peaks and projections across stages") +
  theme(
    axis.text.x = element_text(hjust = 1, vjust = 1, size = 8),
    axis.text.y = element_text(size =8),
    axis.title = element_text(size = 9),
    plot.title = element_text(size = 9, hjust = 0.5),
    legend.title = element_text(size = 9),
    legend.text  = element_text(size = 8),
    panel.grid = element_blank()
  )
  dev.off()


## Figure 4b
#Load homology data
GR_homology <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/GR_homology.rds")
table(GR_homology$homology)

df_plot <- GR_homology %>%
  as.data.frame() %>%
  mutate(group = ifelse(homology == "Not projected", "Singleton PADREs",
                  ifelse(homology == "Projected with overlap", "Homeologous PADREs",
                    ifelse(homology == "Projected without overlap", "Homeologous regions",
                      ifelse(homology == "Reciprocal overlap", "Homeologous PADREs", NA)))),
         group = factor(group, levels = c("Homeologous PADREs", "Homeologous regions", "Singleton PADREs"))) %>%
  select(seqnames, Geneid, subgenome, group)

head(df_plot)

#pdf(file.path(plot_path, "Figure4b.pdf"), height = 3, width = 5)
#df_plot %>%
#  group_by(subgenome, group) %>%
#  summarise(N_peaks = dplyr::n()) %>%
#  group_by(subgenome) %>%
#  mutate(perc = N_peaks / sum(N_peaks) * 100) %>%
#  ungroup() %>%
#  ggplot(aes(x = subgenome, y = N_peaks, fill = group)) + 
#  geom_bar(stat = "identity") +
#  geom_text(aes(label = paste0(N_peaks, "\n(", round(perc, 1), "%)")),
#            size = 3, position = position_stack(vjust = 0.5)) +
#  scale_y_continuous(labels = scales::comma) +
#  scale_fill_manual(values = paper_colors) +
#  theme_classic() +
#  labs(
#    x = "Subgenomes", 
#    y = "Number of Peaks", 
#    fill = "Homology group"
#  )
#dev.off()

## Fisher test to check overlapping vs non-overlapping
#
#fisher_data <- table(df_plot$subgenome, df_plot$group)[, 1:2]
#fisher.test(fisher_data)

## Figure 4b_v2: absolute numbers on barplots, percentatges on stacked barplots
paper_colors <- c(`Homeologous PADREs` = "#33A02C",
                  `Homeologous regions` = "#1F78B4", 
                  `Singleton PADREs` =  "#FF7F00")

### absolute numbers
pdf(file.path(plot_path, "Figure4b1_v2.pdf"), height = 4, width = 2.5)
df_plot %>%
  group_by(subgenome, group) %>%
  summarise(N_peaks = dplyr::n(), .groups = "drop") %>%
  ggplot(aes(x = subgenome, y = N_peaks, fill = group)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = -Inf, colour = "black") +
  facet_wrap(~ group, ncol = 1, scales = "fixed") +
  scale_y_continuous(labels = scales::comma) +
  scale_fill_manual(values = paper_colors) +
  theme_classic() +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.border = element_blank(),
        axis.line.x = element_line()) +
  labs(x = NULL, y = NULL)
dev.off()

### percentages
df_perc <- df_plot %>%
  group_by(subgenome, group) %>%
  summarise(N_peaks = dplyr::n(), .groups = "drop") %>%
  group_by(subgenome) %>%
  mutate(perc    = N_peaks / sum(N_peaks) * 100,
         cumperc = cumsum(perc)) %>%
  ungroup()

# Boundaries between groups (exclude the last group = top of bar at 100%)
df_boundaries <- df_perc %>%
  filter(as.integer(group) < nlevels(group)) %>%
  select(subgenome, group, cumperc) %>%
  pivot_wider(names_from = subgenome, values_from = cumperc)

bar_width <- 0.80
pdf(file.path(plot_path, "Figure4b2_v2.pdf"), height = 4, width = 4)
ggplot(df_perc, aes(x = subgenome, y = perc, fill = group)) +
  geom_bar(stat = "identity", width = bar_width) +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  scale_fill_manual(values = paper_colors) +
  theme_classic() +
  theme(legend.position = "none") +
  labs(x = NULL, y = NULL)
dev.off()

#### Figure 4g ####

# Load GO environment
load("/home/apardo/Ccarpio/damir_paper/panels_paper/Figure4/GO_env.RData")

enh_great_list
tss_great_list

# Enhancers
enh_tb <- getEnrichmentTable(enh_great_list$`04_Mid_segmentation`)

# Get GO levels (BP ontology)
go_levels <- as.list(GOBPANCESTOR)

# Count ancestors as a proxy for depth
go_depth <- sapply(go_levels, function(x) length(na.omit(x)))

# Merge with your table
enh_tb$go_depth <- go_depth[enh_tb$id]
head(enh_tb)
nrow(enh_tb)

# Save whole tb for Supplementary table
write.xlsx(enh_tb, "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure4/tables/enh_tb.xlsx")


# Filtering to get significant GO terms
enh_tb_selected <- enh_tb %>%
  filter(p_adjust < 0.05,
         observed_gene_hits > 10,
         gene_set_size < 1500, # To filter out too general GO terms. Gene set size correspond to the "background noise" -> n genes in the background
          go_depth > 4, # remove top-level terms like "biological process"
          description != "")

head(enh_tb_selected)
nrow(enh_tb_selected)

# Change column names to turn it into a format compatible with cluterProfiler
enh_cp_ready <- enh_tb_selected %>%
  mutate(GeneRatio = paste0(observed_gene_hits, "/", gene_set_size)) %>%  # or observed_region_hits, depending on what you prefer)
  rename(
    ID = id,
    Description = description,
    BgRatio = gene_set_size,         # number of genes in the background set
    pvalue = p_value,
    p.adjust = p_adjust,
    qvalue = p_adjust_hyper,           # optional
    Count = observed_gene_hits
  ) %>%
  select(ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, Count)

# Make format compatible with cluterProfiler
enh_fake_enrich <- new("enrichResult",
  result = enh_cp_ready,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  organism = "unknown",
  keytype = "UNKNOWN",
  ontology = "GO",
  gene = character(0),             # empty character vector
  universe = character(0),         # empty character vector
  geneSets = list(),               # empty list
  readable = FALSE
)


#Key point (by Katarina):
#dotplot() does not globally rank GO terms before selecting categories. Instead, it first subsets the results using showCategory, 
#and only then reorders the selected terms for display. Because of this, changing showCategory (e.g. from 10 to 20) can change 
#both the membership and the order of GO terms shown—even for overlapping terms.
# 
#This is especially relevant for GeneRatio because:
# 
#GeneRatio is stored as a character string (e.g. “5/123”), not a numeric value
# 
#orderBy = "GeneRatio" controls axis display only, not term selection
# 
#As a result, “top 10” terms are not guaranteed to match across plots with different showCategory values
# 
#Recommended practice for reproducible figures:
#- Convert GeneRatio to a numeric value
#- Explicitly order enrichment results by GeneRatio before plotting
#- Use showCategory strictly for visualization


 # Extract enrichment results
df <- as.data.frame(enh_fake_enrich)
 
# Convert GeneRatio from "x/y" to numeric
df$GeneRatio_num <- sapply(
  df$GeneRatio,
  function(x) {
    r <- as.numeric(strsplit(x, "/")[[1]])
    r[1] / r[2]
  }
)
 
# Global ordering by GeneRatio (descending)
df_ordered <- df[order(df$GeneRatio_num, decreasing = TRUE), ]
 
# dotplot() only accepts enrichment objects, not data.frames; if you pre-order results, you must either update the @result slot or use ggplot directly.)
p_enh <- ggplot(df_ordered[1:10, ],
       aes(
         x = GeneRatio_num,
         y = reorder(Description, GeneRatio_num),
         size = Count,
         colour = p.adjust
       )) +
  geom_point(shape=16) +
  labs(x = "Gene ratio") +
  theme_classic() +
  theme(axis.title.y = element_blank()) +
  scale_colour_viridis_c(
  option = "C",
  trans = "log10",
  direction = -1
  #labels = scales::label_number(accuracy = 0.001)
) +
  scale_size(range = c(2, 8)) +
  scale_y_discrete(labels = scales::label_wrap(30))

pdf(file.path(plot_path, "GO_enh.pdf"), width=6, height=8)
p_enh
dev.off()

p_enh2 <- ggplot(df_ordered[1:10, ],
       aes(
         x = GeneRatio_num,
         y = reorder(Description, GeneRatio_num),
         size = Count,
         colour = p.adjust
       )) +
  geom_point(shape=16) +
  labs(x = "Gene ratio") +
  theme_classic() +
  theme(axis.title.y = element_blank()) +
  scale_color_distiller(palette = "RdBu",
                        trans = "log10",
                        direction = 1) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.05))) +
  scale_size(range = c(4, 12)) +
  scale_y_discrete(labels = scales::label_wrap(30))

pdf(file.path(plot_path, "GO_enh_v2.pdf"), width=6, height=8)
p_enh2
dev.off()


#---------------------------------------------------
# TSS
tss_tb <- getEnrichmentTable(tss_great_list$`03_Early_segmentation`)

# Merge GO depth with your table
tss_tb$go_depth <- go_depth[tss_tb$id]

# Save whole tb for Supplementary table
write.xlsx(tss_tb, "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure4/tables/tss_tb.xlsx")


# Filtering to get significant GO terms
tss_tb_selected <- tss_tb %>%
  filter(p_adjust < 0.05,
         observed_gene_hits > 10,
         gene_set_size < 1500, # To filter out too general GO terms. Gene set size correspond to the n genes annotated in the background
         go_depth > 4, # remove top-level terms like "biological process"
         description != "")

# Change column names to turn it into a format compatible with cluterProfiler
tss_cp_ready <- tss_tb_selected %>%
  mutate(GeneRatio = paste0(observed_gene_hits, "/", gene_set_size)) %>%  # or observed_region_hits, depending on what you prefer)
  rename(
    ID = id,
    Description = description,
    BgRatio = gene_set_size,         # number of genes in the background set
    pvalue = p_value,
    p.adjust = p_adjust,
    qvalue = p_adjust_hyper,           # optional
    Count = observed_gene_hits
  ) %>%
  select(ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, Count)

# Make format compatible with cluterProfiler
tss_fake_enrich <- new("enrichResult",
  result = tss_cp_ready,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  organism = "unknown",
  keytype = "UNKNOWN",
  ontology = "GO",
  gene = character(0),             # empty character vector
  universe = character(0),         # empty character vector
  geneSets = list(),               # empty list
  readable = FALSE
)

 # Extract enrichment results
df <- as.data.frame(tss_fake_enrich)
 
# Convert GeneRatio from "x/y" to numeric
df$GeneRatio_num <- sapply(
  df$GeneRatio,
  function(x) {
    r <- as.numeric(strsplit(x, "/")[[1]])
    r[1] / r[2]
  }
)
 
# Global ordering by GeneRatio (descending)
df_ordered <- df[order(df$GeneRatio_num, decreasing = TRUE), ]
 
# dotplot() only accepts enrichment objects, not data.frames; if you pre-order results, you must either update the @result slot or use ggplot directly.)
p_tss <- ggplot(df_ordered,
       aes(
         x = GeneRatio_num,
         y = reorder(Description, GeneRatio_num),
         size = Count,
         colour = p.adjust
       )) +
  geom_point(shape=16) +
  labs(x = "Gene ratio") +
  theme_classic() +
  theme(axis.title.y = element_blank()) +
  scale_colour_viridis_c( # scale_col_distiller palette RdBu 
  option = "C",
  trans = "log10",
  direction = -1
  #labels = scales::label_number(accuracy = 0.001)
) +
  scale_size(range = c(2, 8)) +
  scale_y_discrete(labels = scales::label_wrap(30))

pdf(file.path(plot_path, "GO_tss.pdf"), width=6, height=8)
p_tss
dev.off()

p_tss2 <- ggplot(df_ordered,
       aes(
         x = GeneRatio_num,
         y = reorder(Description, GeneRatio_num),
         size = Count,
         colour = p.adjust
       )) +
  geom_point(shape=16) +
  labs(x = "Gene ratio") +
  theme_classic() +
  theme(axis.title.y = element_blank()) +
  scale_color_distiller(palette = "RdBu",
                        trans = "log10",
                        direction = 1) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 4), expand = expansion(mult = c(0.08, 0.05))) +
  scale_size(range = c(4, 12)) +
  scale_y_discrete(labels = scales::label_wrap(30))

pdf(file.path(plot_path, "GO_tss_v2.pdf"), width=6, height=8)
p_tss2
dev.off()




p_combined <- p_enh + p_tss + plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.box = "horitzontal",          # stack color & size legends
    #plot.margin = margin(t = 5, r = 5, b = 5, l = 70),
    legend.title = element_text(size = 9),    # smaller legend titles
    legend.text  = element_text(size = 7),    # smaller legend labels
    legend.key.size = unit(0.4, "cm"),         # smaller legend dots
    legend.spacing.y = unit(0.1, "cm"),   # vertical space between legends
    legend.margin = margin(t = 1, b = 1)  # internal margins
  ) 


ggsave(file.path(plot_path, "Fig4g.pdf"), plot = p_combined, width = 13.163, height = 7)

p_combined2 <- p_enh2 + p_tss2 + plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size = 11),
    legend.text  = element_text(size = 9),
    legend.key.size = unit(0.4, "cm"),
    legend.spacing.y = unit(0.1, "cm"),
    legend.margin = margin(t = 1, b = 1),
    text = element_text(size = 14),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 13)
  )

p_combined2 <- p_combined2 &
  scale_size(range = c(3, 11))

ggsave(file.path(plot_path, "Fig4g_v2.pdf"), plot = p_combined2, width = 10, height = 8)
