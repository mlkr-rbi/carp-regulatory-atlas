#######################################################################################
#                                       Figure 5                                      #
#######################################################################################
# Version: 1
# Created: 22-Oct-2025
# Updated: 19-Feb-2026
# Context: Create pannels for figure 5
# Modifications: Add changes in grid, labels, groups included in heatmap

library(rtracklayer)
library(tidyverse)
library(genomation)
library(GenomicRanges)
library(RColorBrewer)
library(reshape2)
library(ggplot2)
suppressPackageStartupMessages(library(ComplexHeatmap))

# Plot path
plot_path <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/plots/v2"

# Fig 5a: projections scheme
# Fig 5b: barplot divided by subgenome 
# Fig 5c: ATAC heatmaps separately by subgenome and adding non-orthologous
# Fig 5d: Screenshot (gene to be changed)
# Sup Fig 5: the heatmaps from the other stages + the sox2 screenshot

#### Fig 5b ####

# Upload homology data for projections between carp and zebrafish
peaks_homology <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/peaks_homology.rds")

# Change homology labels
peaks_homology2 <- peaks_homology %>%
    as.data.frame() %>%
    mutate(homology = ifelse(zf_homo_simplified == "NotProjectedZf", "Non-orthologous PADREs",
                                    ifelse(zf_homo_simplified == "OverlapCarpZf", "Orthologous and homologous PADREs",
                                      ifelse(zf_homo_simplified == "OverlapZf", "Orthologous PADREs",
                                        ifelse(zf_homo_simplified == "ProjectedZf", "Orthologous regions", NA)))),
            homology = factor(homology, levels = c("Orthologous and homologous PADREs", "Orthologous PADREs", "Orthologous regions", "Non-orthologous PADREs"))) %>%
    GRanges()

# Prepare data for plotting
nA <- peaks_homology2 %>%
  as.data.frame() %>%
  filter(subgenome == "A") %>%
  nrow()

nB <- peaks_homology2 %>%
  as.data.frame() %>%
  filter(subgenome == "B") %>%
  nrow()


paper_colors <- c(`Orthologous and homologous PADREs` = "#33A02C",
                  `Orthologous PADREs` = "#1F78B4",
                  `Orthologous regions` =  "#FF7F00",
                  `Non-orthologous PADREs` = "#6A3D9A") 

homo_barplot <- peaks_homology2 %>%
  as.data.frame() %>%
  mutate(N_subgenome = ifelse(subgenome == "A", nA,
                          ifelse(subgenome == "B", nB, NA))) %>%
  group_by(subgenome, N_subgenome, homology) %>%
  summarise(N = n()) %>%
  ungroup() %>%
  mutate(Freq = round(N/N_subgenome*100, 1),
         Freq = paste0(Freq, "%")) %>%
  ggplot(aes(x = subgenome, y = N, fill = homology)) +
    geom_bar(position = "stack", stat = "identity", width = 0.8) +
    theme_classic() +
    theme(legend.position = "none") +
    #labs(x = " ", y = "Number of Peaks", fill = "Homology group", title = "Projections Carp to Zebrafish") +
    geom_text(aes(label = paste0(N, "\n(", Freq, "%)")),
            size = 3, position = position_stack(vjust = 0.5)) +
    scale_y_continuous(labels = ~ format(.x, scientific = FALSE)) + 
    scale_fill_manual(values = paper_colors)

# Export plot
pdf(file.path(plot_path, "Figure5b_v2.pdf"), height = 8, width = 6) # line plot axis on the left 
homo_barplot
dev.off()


# Add plot with the difference between subgenomes
diff_data <- peaks_homology2 %>%
  as.data.frame() %>%
  mutate(N_subgenome = ifelse(subgenome == "A", nA,
                          ifelse(subgenome == "B", nB, NA))) %>%
  group_by(subgenome, N_subgenome, homology) %>%
  summarise(N = n(), .groups = "drop") %>%
  mutate(Freq = N / N_subgenome * 100) %>%
  select(subgenome, homology, Freq) %>%
  pivot_wider(names_from = subgenome, values_from = Freq, names_prefix = "pct_") %>%
  mutate(
    diff = pct_B - pct_A,
    direction = ifelse(diff < 0, "A > B", "B > A"),
    label = ifelse(diff > 0,
                   paste0("+", round(diff, 1), " pp"),
                   paste0(round(diff, 1), " pp")),
    homology = factor(homology, levels = rev(c(
      "Orthologous and homologous PADREs",
      "Orthologous PADREs",
      "Orthologous regions",
      "Non-orthologous PADREs"
    )))
  )

diff_colors <- c("A > B" = "#a18eb0ff", "B > A" = "#88b4aaff")

label_nudge <- ifelse(diff_data$diff < 0, -0.05, 0.05)
label_hjust  <- ifelse(diff_data$diff < 0, 1, 0)

diff_plot <- ggplot(diff_data, aes(x = diff, y = homology, fill = direction)) +
  geom_col(width = 0.6) +
  geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.4) +
  geom_text(aes(x = diff + label_nudge, label = label, hjust = label_hjust),
            size = 3.5) +
  scale_fill_manual(values = diff_colors) +
  scale_x_continuous(limits = c(-1, 1) * max(abs(diff_data$diff)) * 1.4) +
  scale_y_discrete(labels = c(
    "Orthologous and homologous PADREs" = "Orthologous &\nhomologous PADREs",
    "Orthologous PADREs"                = "Orthologous PADREs",
    "Orthologous regions"               = "Orthologous regions",
    "Non-orthologous PADREs"            = "Non-orthologous PADREs"
  )) +
  labs(x = "Difference (B% - A%)", y = NULL, fill = NULL) +
  theme_classic() +
  theme(
    axis.text.y  = element_blank(),
    axis.title.x = element_text(size = 10),
    legend.position = "bottom",
    legend.key.size  = unit(0.5, "cm")
  )

pdf(file.path(plot_path, "Figure5b_diff_v2.pdf"), height = 8, width = 8)
diff_plot
dev.off()


#### Fig 5c ####

#### Just for mid somites ####
# Import peaks data
aToZf <- import("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/aPeaksToZf.bed")
bToZf <- import("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/bPeaksToZf.bed")
aPeaks <- read.table("/home/apardo/Ccarpio/damir_paper/permissiveSet/data/a_all_fields.tsv", sep = "\t", header = TRUE) %>% GRanges
bPeaks <- read.table("/home/apardo/Ccarpio/damir_paper/permissiveSet/data/b_all_fields.tsv", sep = "\t", header = TRUE) %>% GRanges

# PADREs data
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/padres_classes.RData")
head(padres)

# Import ATAC signals for ZF -- > targets
tracks_zf <- import("https://danio-code-dcc.genereg.net/files/annotated_files/ATAC-seq/DCD000152BS/ATAC-seq_Skarmeta_Lab_0001AS.DCD000395SQ.danRer11.USERpanosfirbas.R1.merged.filt.tn5.rpm.signal.bigwig")

#Fixing seqnames in zf
seqlevels(tracks_zf) <- gsub( ".*_", "", seqlevels(tracks_zf))
seqlevels(tracks_zf) <- gsub( "chr", "", seqlevels(tracks_zf))
seqlevels(tracks_zf) <- gsub( "v", ".", seqlevels(tracks_zf))

# Import ATAC signals for carp
ATAC_root <- "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/Carp_ATAC_R1_bigwig/"
ATAC_suffix <- "_R1.mLb.clN.bigWig"
tracks_carp <- import(paste0(ATAC_root, "Mid_segmentation", ATAC_suffix))

# Keep just Geneid and homology
homology_groups <- peaks_homology2 %>%
  as.data.frame() %>%
  select(Geneid, homology)

table(homology_groups$homology)

# Create peaks matrix (GRange object with ATAC peak coordinates)
peak_mat <- padres[["Msomites_10"]]  %>% 
    as.data.frame() %>%
    dplyr::filter(name != "Quies") %>%
    inner_join(homology_groups, by = "Geneid") %>%
    GRanges()
mcols(peak_mat) <- mcols(peak_mat)[c("Geneid", "subgenome", "homology")]

length(peak_mat)
table(peak_mat$subgenome)
sum(is.na(peak_mat$subgenome))
table(peak_mat$subgenome, peak_mat$homology)
sum(aPeaks$Geneid %in% peak_mat$Geneid)
sum(bPeaks$Geneid %in% peak_mat$Geneid)
sum(aPeaks$Geneid %in% peak_mat$Geneid) + sum(bPeaks$Geneid %in% peak_mat$Geneid) # Same peaks as in peak_mat so everything is OK

# Divide by the subgenome
peak_mat_a <- peak_mat %>% #80604
 as.data.frame() %>%
 filter(subgenome == "A") %>%
 GRanges()

peak_mat_b <- peak_mat %>% #87357
 as.data.frame() %>%
 filter(subgenome == "B") %>%
 GRanges()

# Create projections matrix
proj_mat_a <- aToZf %>%
  as.data.frame() %>%
  rename(Geneid = name) %>%
  select(-score) %>%
  inner_join(homology_groups, by = "Geneid") %>%
  filter(Geneid %in% peak_mat_a$Geneid) %>%
    GRanges()

proj_mat_b <- bToZf %>%
  as.data.frame() %>%
  rename(Geneid = name) %>%
  select(-score) %>%
  inner_join(homology_groups, by = "Geneid") %>%
  filter(Geneid %in% peak_mat_b$Geneid) %>%
    GRanges()



# Add the non-othologous
## selecting non projected A peaks
carpSpecificA <- peak_mat_a %>% 
  as.data.frame() %>%
  select(-subgenome) %>%
  filter(homology == "Non-orthologous PADREs") %>%
  GRanges()

# merge non-orthologous with the projected peaks
projAllA <- c(proj_mat_a, carpSpecificA) #80604
length(projAllA)

## selecting non projected A peaks
carpSpecificB <- peak_mat_b %>% 
  as.data.frame() %>%
  select(-subgenome) %>%
  filter(homology == "Non-orthologous PADREs") %>%
  GRanges()

# merge non-orthologous with the projected peaks
projAllB <- c(proj_mat_b, carpSpecificB) #80604
length(projAllB) #87357
table(seqnames(projAllB))
# Ensure all GRanges have the same order
idx <- peak_mat_a$Geneid
names(peak_mat_a) <- peak_mat_a$Geneid
names(projAllA) <- projAllA$Geneid
projAllA <- projAllA[idx]

idx <- peak_mat_b$Geneid
names(peak_mat_b) <- peak_mat_b$Geneid
names(projAllB) <- projAllB$Geneid
projAllB <- projAllB[idx]

summary(width(proj_mat_b))
summary(width(carpSpecificB))

# Create a function to calculate the Score Matrix for the original peaks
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

# I'm having problems running the function with sequences from two genomes so I will add the carp sequences in the zf track but with score = 0
null_carp_track <- tracks_carp %>% 
    as.data.frame() %>%
    mutate(score = 0) %>%
    GRanges()

new_tracks_zf <- c(tracks_zf, null_carp_track)

matrixApeaks <- makeScoreMatrix(windowsGR = peak_mat_a, targetGR= tracks_carp) # scoreMatrix with dims: 80600 400
matrixAproj <- makeScoreMatrix(windowsGR = projAllA, targetGR= new_tracks_zf) # scoreMatrix with dims: 80590 400
matrixBpeaks <- makeScoreMatrix(windowsGR = peak_mat_b, targetGR= tracks_carp) # scoreMatrix with dims: 87350 400
matrixBproj <- makeScoreMatrix(windowsGR = projAllB, targetGR= new_tracks_zf) # scoreMatrix with dims: 87343 400


# Group matrices by subgenome to plotpeaks and projections together
matrices_A <- list(matrixApeaks, matrixAproj)
matrices_B <- list(matrixBpeaks, matrixBproj)

matrices_A <- ScoreMatrixList(matrices_A)
matrices_B <- ScoreMatrixList(matrices_B)

matrices_A <- intersectScoreMatrixList(matrices_A)
matrices_B <- intersectScoreMatrixList(matrices_B)

names(matrices_A) <- c("A signal", "Zf signal")
names(matrices_B) <- c("B signal", "Zf signal")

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
scoreMat_segs_A <- projAllA$homology[
  as.integer(rownames(matrices_A[[2]]))
  ]

tmp <- fix_group_order(
  matrices_A,
  scoreMat_segs_A,
  c("Orthologous and homologous PADREs", "Orthologous PADREs", "Orthologous regions", "Non-orthologous PADREs")
)

matrices_A <- tmp$mats
group <- tmp$group
matrices_A <- ScoreMatrixList(matrices_A)

#plot_name <- "Fig5c_A.pdf"
#pdf(file.path(plot_path, plot_name), height = 3, width = 4)
#multiHeatMatrix(matrices_A, col = brewer.pal(9, "Blues"),
#                xcoords = c(-2000, 2000), group = group,
#                order = FALSE, group.col = paper_colors,
#                cex.lab = .5, cex.axis = .5, cex.legend = .5,
#                winsorize = c(0, 99), common.scale = TRUE)
#
#dev.off()


# Fig5c_A with gap before PADRES Non-orthologous PADRES nad a line between the other groups
orth_homPADREs_idx  <- which(group == "Orthologous and homologous PADREs")
orthPADREs_idx <- which(group == "Orthologous PADREs")
orthRegions_idx  <- which(group == "Orthologous regions")
NonOrthPADREs_idx  <- which(group == "Non-orthologous PADREs")

n_line <- max(5,  round(length(group) * 0.002))  # thin black line between groups 1 and 2
n_gap  <- max(200, round(length(group) * 0.05))   # wider white gap before Singleton PADREs

sep_line <- matrix(NA_real_, nrow = n_line, ncol = ncol(matrices_A[[1]]))
sep_gap  <- matrix(NA_real_, nrow = n_gap,  ncol = ncol(matrices_A[[1]]))

mat_list_v2 <- lapply(matrices_A, function(m) {
  new_mat <- rbind(as.matrix(m)[orth_homPADREs_idx, ],
                   sep_line,
                   as.matrix(m)[orthPADREs_idx, ],
                   sep_line,
                   as.matrix(m)[orthRegions_idx, ],
                   sep_gap,
                   as.matrix(m)[NonOrthPADREs_idx, ])
  new("ScoreMatrix", new_mat)
})
names(mat_list_v2) <- names(matrices_A)
class(mat_list_v2) <- "ScoreMatrixList"
matrices_A_v2 <- mat_list_v2

group_v2 <- factor(
  c(rep("Orthologous and homologous PADREs",  length(orth_homPADREs_idx)),
    rep("line1",               n_line),
    rep("Orthologous PADREs", length(orthPADREs_idx)),
    rep("line2",               n_line),
    rep("Orthologous regions", length(orthRegions_idx)),
    rep("gap",                n_gap),
    rep("Non-orthologous PADREs",   length(NonOrthPADREs_idx))),
  levels = c("Orthologous and homologous PADREs", "line1", "Orthologous PADREs", "line2", "Orthologous regions", "gap", "Non-orthologous PADREs")
)


paper_colors_v2 <- c(`Orthologous and homologous PADREs` = "#33A02C",
                     `line1`               = "black",
                     `Orthologous PADREs` = "#1F78B4",
                     `line2`               = "black",
                     `Orthologous regions` =  "#FF7F00",
                     `gap`                = "white",
                     `Non-orthologous PADREs` = "#6A3D9A") 


plot_name <- "Fig5c_A_v2.pdf"
pdf(file.path(plot_path, plot_name), height = 3, width = 4)
multiHeatMatrix(matrices_A_v2, col = brewer.pal(9, "Blues"),
                xcoords = c(-2000, 2000), group = group_v2,
                order = FALSE, group.col = paper_colors_v2,
                cex.lab = .5, cex.axis = .5, cex.legend = .5,
                winsorize = c(0, 99), common.scale = TRUE)
dev.off()

names(matrices_A_v2) <- rep("", length(matrices_A_v2))
plot_name <- "Fig5c_A_v2NoTitle.pdf"
pdf(file.path(plot_path, plot_name), height = 3, width = 4)
multiHeatMatrix(matrices_A_v2, col = brewer.pal(9, "Blues"),
                xcoords = c(-2000, 2000), group = group_v2,
                order = FALSE, group.col = paper_colors_v2,
                cex.lab = .5, cex.axis = .5, cex.legend = .5,
                winsorize = c(0, 99), common.scale = TRUE)
dev.off()




# Score plot
position_values <- seq(-2000, 2000, length.out = ncol(matrices_A[[1]])) # Positions
groups <- levels(group) # Group names
n_matrices <- length(matrices_A)

#httpgd::hgd()
pdf(file.path(plot_path, "Fig5c_Ascoreplot.pdf"), height = 2.750, width = 6.463)  # wider if multiple plots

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
scoreMat_segs_B <- projAllB$homology[
  as.integer(rownames(matrices_B[[2]]))
  ]
  
tmp <- fix_group_order(
  matrices_B,
  scoreMat_segs_B,
  c("Orthologous and homologous PADREs", "Orthologous PADREs", "Orthologous regions", "Non-orthologous PADREs")
)

matrices_B <- tmp$mats
group <- tmp$group
matrices_B <- ScoreMatrixList(matrices_B)

#plot_name <- "Fig5c_B.pdf"
#pdf(file.path(plot_path, plot_name), height = 3, width = 4)
#multiHeatMatrix(matrices_B, col = brewer.pal(9, "Blues"),
#                xcoords = c(-2000, 2000), group = group,
#                order = FALSE, group.col = paper_colors,
#                cex.lab = .5, cex.axis = .5, cex.legend = .5,
#                winsorize = c(0, 99), common.scale = TRUE)
#
#dev.off()

# Fig5c_B with gap before PADRES Non-orthologous PADRES nad a line between the other groups
orth_homPADREs_idx  <- which(group == "Orthologous and homologous PADREs")
orthPADREs_idx <- which(group == "Orthologous PADREs")
orthRegions_idx  <- which(group == "Orthologous regions")
NonOrthPADREs_idx  <- which(group == "Non-orthologous PADREs")

n_line <- max(5,  round(length(group) * 0.002))  # thin black line between groups 1 and 2
n_gap  <- max(200, round(length(group) * 0.05))   # wider white gap before Singleton PADREs

sep_line <- matrix(NA_real_, nrow = n_line, ncol = ncol(matrices_B[[1]]))
sep_gap  <- matrix(NA_real_, nrow = n_gap,  ncol = ncol(matrices_B[[1]]))

mat_list_v2 <- lapply(matrices_B, function(m) {
  new_mat <- rbind(as.matrix(m)[orth_homPADREs_idx, ],
                   sep_line,
                   as.matrix(m)[orthPADREs_idx, ],
                   sep_line,
                   as.matrix(m)[orthRegions_idx, ],
                   sep_gap,
                   as.matrix(m)[NonOrthPADREs_idx, ])
  new("ScoreMatrix", new_mat)
})
names(mat_list_v2) <- names(matrices_B)
class(mat_list_v2) <- "ScoreMatrixList"
matrices_B_v2 <- mat_list_v2

group_v2 <- factor(
  c(rep("Orthologous and homologous PADREs",  length(orth_homPADREs_idx)),
    rep("line1",               n_line),
    rep("Orthologous PADREs", length(orthPADREs_idx)),
    rep("line2",               n_line),
    rep("Orthologous regions", length(orthRegions_idx)),
    rep("gap",                n_gap),
    rep("Non-orthologous PADREs",   length(NonOrthPADREs_idx))),
  levels = c("Orthologous and homologous PADREs", "line1", "Orthologous PADREs", "line2", "Orthologous regions", "gap", "Non-orthologous PADREs")
)


paper_colors_v2 <- c(`Orthologous and homologous PADREs` = "#33A02C",
                     `line1`               = "black",
                     `Orthologous PADREs` = "#1F78B4",
                     `line2`               = "black",
                     `Orthologous regions` =  "#FF7F00",
                     `gap`                = "white",
                     `Non-orthologous PADREs` = "#6A3D9A") 


plot_name <- "Fig5c_B_v2.pdf"
pdf(file.path(plot_path, plot_name), height = 3, width = 4)
multiHeatMatrix(matrices_B_v2, col = brewer.pal(9, "Blues"),
                xcoords = c(-2000, 2000), group = group_v2,
                order = FALSE, group.col = paper_colors_v2,
                cex.lab = .5, cex.axis = .5, cex.legend = .5,
                winsorize = c(0, 99), common.scale = TRUE)
dev.off()

names(matrices_B_v2) <- rep("", length(matrices_B_v2))
plot_name <- "Fig5c_B_v2NoTitle.pdf"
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
pdf(file.path(plot_path, "Fig5c_Bscoreplot.pdf"), height = 2.750, width = 6.463)  # wider if multiple plots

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


# Heatmaps
## Transform to ScoreMatrixList
matrices <- ScoreMatrixList(matrices_by_subgenome)

## Intersect score matrices
m.intersect <- intersectScoreMatrixList(matrices)
names(m.intersect) <- c("Carp peaks", "Projections to Zebrafish")

scoreMat_segs <- l_peaks$projections$homo_group[
  as.integer(rownames(m.intersect[[2]]))
  ]

paper_colors <- c("#6A3D9A", "#33A02C", "#1F78B4")

pdf(file.path(plot_path, "Fig5B_heatmap_v2.pdf"), height = 3, width = 4) 
  multiHeatMatrix(m.intersect, col = brewer.pal(9, "Blues"),
                  xcoords = c(-2000, 2000), group = factor(scoreMat_segs),
                  order = TRUE, group.col = paper_colors,
                  cex.lab = .5, cex.axis = .5, cex.legend = .5,
                  winsorize = c(0, 99), common.scale = TRUE)
  
dev.off()

## Fig5B: plot metaplots separately
# Score plot
position_values <- seq(-2000, 2000, length.out = ncol(m.intersect[[1]])) # Positions
groups <- levels(scoreMat_segs) # Group names
n_matrices <- length(m.intersect)

#httpgd::hgd()
pdf(file.path(plot_path, "Fig5B_score_v2.pdf"), height = 2.750, width = 6.463)  # wider if multiple plots

# Set up plotting grid: 1 row, n_matrices columns
par(mfrow = c(1, n_matrices), mar = c(4, 4, 2, 1))  # adjust margins if needed

colors <- paper_colors[c(2, 1, 3)]

# Loop over matrices and plot separately
for (i in seq_along(m.intersect)) {
  mat <- m.intersect[[i]]
  
  # Create empty plot for this matrix
  plot(NULL,
       xlim = range(position_values),
       ylim = c(0, 0.8),
       xlab = "Position relative to center",
       ylab = "Average signal",
       cex.lab = 0.7,
       main = names(m.intersect)[i])  # title for each subplot

  # Plot lines for each group
  for (g in seq_along(groups)) {
    avg_values <- colMeans(mat[scoreMat_segs == groups[g], , drop = FALSE], na.rm = TRUE)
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




# bind datasets
#original_peaks <- c(stage_a, stage_b)
#proj_subgenome <- c(atob, btoa) %>%
#    as.data.frame() %>%
#    rename(Geneid = name) %>%
#    GRanges
#proj_zf <- c(atozf, btozf)%>%
#    as.data.frame() %>%
#    rename(Geneid = name) %>%
#    GRanges

# Create list of matrices for peaks
#l_peaks <- list(peaks_a = stage_a,
#                peaks_b = stage_b,
#                subgenome_projections_a = atob,
#                subgenome_projections_b = btoa,
#                zf_projections_a = atozf,
#                zf_projections_b = btozf)
#
## Create list of matrices for ATAC signals
#l_tracks <- list(peaks_a = tracks_carp,
#                 peaks_b = tracks_carp,
#                 subgenome_projections_a = tracks_carp,
#                 subgenome_projections_b = tracks_carp,
#                 zf_projections_a = tracks_zf,
#                 zf_projections_b = tracks_zf)
#
## Score matrices 
#matrices_by_subgenome <- lapply(names(l_peaks), function(name) {
#    ScoreMatrixBin(
#      windows = as(resize(l_peaks[[name]], 4000, fix = "center"), #Resizes each region in windows to be 4,000 bp wide, keeping the original center fixed.
#                                              # This means each region is now ±2000 bp from its midpoint 
#                                      Class = "GRanges"), 
#      target = l_tracks[[name]],
#      weight.col = "score",
#      bin.num = 400, # 4000/400 = 10 --> Each window will be divided into 400 equal-width bins of 10 bp
#      strand.aware = TRUE
#    )
#  })

# Divide by subgenome
matrices_A <- matrices_by_subgenome[c(1, 3, 5)]
matrices_B <- matrices_by_subgenome[c(2, 4, 6)]

names(matrices_A) <- names(l_peaks)[c(1, 3, 5)]
names(matrices_B) <- names(l_peaks)[c(2, 4, 6)]

# Transform to ScoreMatrixList
matrices_A <- ScoreMatrixList(matrices_A)
matrices_B <- ScoreMatrixList(matrices_B)

# Intersect score matrices
A.intersect <- intersectScoreMatrixList(matrices_A)
B.intersect <- intersectScoreMatrixList(matrices_B)

# Plot heatmaps
## A
plot_name <- "Fig5B_heatmapA_v1.pdf"

pdf(file.path(plot_path, plot_name), height = 5, width = 7)
  multiHeatMatrix(A.intersect, col = brewer.pal(9, "Blues"),
                  xcoords = c(-2000, 2000), order = TRUE,
                  cex.lab = .5, cex.axis = .5, cex.legend = .5,
                  winsorize = c(0, 99), common.scale = TRUE)
dev.off()

## B
plot_name <- "Fig5B_heatmapB_v1.pdf"

pdf(file.path(plot_path, plot_name), height = 5, width = 7)
  multiHeatMatrix(B.intersect, col = brewer.pal(9, "Blues"),
                  xcoords = c(-2000, 2000), order = TRUE,
                  cex.lab = .5, cex.axis = .5, cex.legend = .5,
                  winsorize = c(0, 99), common.scale = TRUE)
dev.off()





# Transform to ScoreMatrixList
#matricesA <- ScoreMatrixList(matrices_by_subgenome[1:3])
#matricesB <- ScoreMatrixList(matrices_by_subgenome[4:6])
matrices <- ScoreMatrixList(matrices_by_subgenome)
names(matrices) <- names(l_peaks)
# Intersect score matrices
#matrices.intersectA <- intersectScoreMatrixList(matricesA)
#matrices.intersectB <- intersectScoreMatrixList(matricesB)
#matrices.intersect <- intersectScoreMatrixList(matrices)




# Score plot
  position_values <- seq(-2000, 2000, length.out = ncol(matrices[[1]])) # Positions
  homoPeak <- c("peaks_a", "peaks_b")
  homoSubg <- c("subgenome_projections_a", "subgenome_projections_b")
  homoZf <- c("zf_projections_a", "zf_projections_b")
  groupA <- c("peaks_a", "subgenome_projections_a", "zf_projections_a")
  groupB <- c("peaks_b", "subgenome_projections_b", "zf_projections_b")
  plot_name <- "Fig5B_score_v1.pdf"
  paper_colors <- c("#A6CEE3", "#B2DF8A",  "#FB9A99")
  line_types <- 1:2
  #httpgd::hgd()
  pdf(file.path(plot_path, plot_name), height = 5, width = 7)
  plot(NULL,
       xlim = range(position_values),
       ylim = c(0, 0.8),
       xlab = "Position relative to center",
       ylab = "Average signal",
       main = "Average signal by Group across Matrices"
  )
  #n_groups <- length(groups) # Colors and line types
  #n_matrices <- length(matrices_A)
  #colors <- paper_colors[1:n_groups]
  #line_types <- 1:n_matrices
  # Plot lines
  for (i in names(matrices)) {
    mat <- matrices[[i]]
    avg_values <- colMeans(mat, na.rm = TRUE)
    q99 <- quantile(avg_values, 0.99)
    avg_values[avg_values > quantile(avg_values, 0.99)] <- q99
    lines(position_values, avg_values,
             col = ifelse(i %in% homoPeak, paper_colors[1], 
                        ifelse(i %in% homoSubg, paper_colors[2],
                            ifelse(i %in% homoZf, paper_colors[3], NA))),
             lty = ifelse(i %in% groupA, line_types[1],
                        ifelse(i %in% groupB, line_types[2], NA)),
             lwd = 1)
  }
  # Add Legend
  legend("topright",
         legend = c("Peaks", "Projections to Subgenome", "Projections to Zebrafish"),
         col = paper_colors,
         lty = 1,
         lwd = 1,
         cex = 0.7,
         bty = "n")
  legend("topleft",
         legend = c("A", "B"),
         lty = line_types,
         lwd = 1,
         cex = 0.7,
         bty = "n")
  dev.off()

  #httpgd::hgd()

save.image(file = "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/data/Fig5.RData")
