#######################################################################################
#                                       Figure 2                                      #
#######################################################################################
# Version: 2
# Created: 30-Sep-2025
# Updated: 04-Mar-2026
# Context: Update stages names and colors for figures 4d and 4f


library(tidyverse)
library(ComplexHeatmap)
library(RColorBrewer)
library(rtracklayer)
library(txdbmaker)
library(genomation)
library(ChIPseeker)
library(plyranges)
library(ggdist)
library(BSgenome.Ccarpio.Ensembl.WagV4.0)
library(kohonen)
library(aweSOM)
library(magrittr)
library(CAGEr)
library(plyranges)
library(philentropy)
library(ggpubr)
library(ggforce)
#BiocManager::install("Gviz", force= TRUE)
library(Gviz)

load("/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/Figure2.RData")

plot_path <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/plots/v2"



# Figure 2A - emission probabilities of the chromHMM model

chromHMMEmissions <- read_tsv(
  "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/carpChromHMM/Feb25_analysis_with_selected_bam_files/emissions_10.txt",
  col_types = cols(
    .default = col_double()
  )
)

mat <- as.matrix(chromHMMEmissions[,-1])
rownames(mat) <- c("EnhA", "OpenChr", "TssA1", "TssA2", "TssFlank2",
                   "TssFlank1", "Bival", "PrC", "Quies", "EnhFlank")
paper_colors <- c("#A6CEE3", "#1F78B4",   "#33A02C",   "#B2DF8A",   "#E31A1C", 
                  "#FB9A99" ,  "#FF7F00",   "#6A3D9A",   "#CAB2D6" ,  "#A1A2A3")

stage_names = c("EnhA", "OpenChr", "TssA1", "TssA2", "TssFlank2",
                "TssFlank1", "Bival", "PrC", "Quies", "EnhFlank")
names(stage_names) <- as.character(1:10)

mat <- mat[c(3, 6, 4, 5, 1, 10, 2, 7, 8, 9), ]

save(mat, file = "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/Fig2A.Rdata")

pdf(file.path(plot_path, "Figure2A.pdf"), height = 3, width = 2.5)
Heatmap(mat,
        cluster_rows = FALSE, cluster_columns = FALSE, show_row_dend = FALSE,
        name = "Probabilities", col = brewer.pal(9, "Blues"),
        row_names_side = "left", column_names_rot = 45,
        row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8),
        heatmap_legend_param = list(
          title_gp = gpar(fontsize = 8),
          labels_gp = gpar(fontsize = 6)
        ))
dev.off()

pdf(file.path(plot_path, "Figure2A_v2.pdf"), height = 2.38, width = 2.3)
Heatmap(mat,
        cluster_rows = FALSE, cluster_columns = FALSE, show_row_dend = FALSE,
        name = "Probabilities", col = brewer.pal(9, "Blues"),
        row_names_side = "left", column_names_rot = 45,
        row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8),
        heatmap_legend_param = list(
          title_gp = gpar(fontsize = 8),
          labels_gp = gpar(fontsize = 6)
        ))
dev.off()

# Figure 2B - Heatmaps of chromatin marks at the ChromHMM segments

#### Plot heatmaps of chromatin mark over annotations

chromHMM_files <- list.files("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/carpChromHMM/Feb25_analysis_with_selected_bam_files/", 
                             pattern = "_dense\\.bed", full.names = TRUE)

chromHMM_segs <- lapply(chromHMM_files, import)
names(chromHMM_segs) <- sapply(chromHMM_segs, function(x) x@trackLine@name)

# TODO:  change ChromHMM segments names and also change the colours for export
#        and big bed creation

windows <- lapply(chromHMM_segs, function(x) x[which(!(x$name == "9"))]) # Exclude quiescent

# I will need this for panel C
lapply(windows, function(x) x %>% group_by(name) %>% summarise(n()))

windows_samples <- lapply(windows, function(x){
  set.seed(3141593)
  tmp <- sample(x, 20000)
  tmp$name <- factor(as.vector(as.vector(stage_names[tmp$name])),
                     levels = stage_names[c(3, 6, 4, 5, 1, 10, 2, 7, 8)])
  tmp <- tmp[order(tmp$name)]
  tmp
})

ATAC_root <- "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/Carp_ATAC_R1_bigwig/"
ChIP_root <- "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/Carp_ChIP_R1_bigwig/"
ATAC_suffix <- "_R1.mLb.clN.bigWig"
ChIP_suffix <- "_Rep1.bigWig"
track_files <- list(Dome = c(ATAC = paste0(ATAC_root, 
                                           "Late_blastula", ATAC_suffix),
                             H3K4me3 = paste0(ChIP_root, 
                                              "Dome_K4me3", ChIP_suffix),
                             H3K27ac = paste0(ChIP_root, 
                                              "Dome_K27ac", ChIP_suffix),
                             H3K27me3 = paste0(ChIP_root, 
                                               "Dome_K27me3", ChIP_suffix)),
                    Esomites = c(ATAC = paste0(ATAC_root, 
                                               "Early_segmentation", ATAC_suffix),
                                 H3K4me3 = paste0(ChIP_root, 
                                                  "EarlySomites_K4me3", ChIP_suffix),
                                 H3K27ac = paste0(ChIP_root, 
                                                  "EarlySomites_K27ac", ChIP_suffix),
                                 H3K27me3 = paste0(ChIP_root, 
                                                   "EarlySomites_K27me3", ChIP_suffix)),
                    Lsomites = c(ATAC = paste0(ATAC_root, 
                                               "Late_segmentation", ATAC_suffix),
                                 H3K4me3 = paste0(ChIP_root, 
                                                  "LateSomites_K4me3", ChIP_suffix),
                                 H3K27ac = paste0(ChIP_root, 
                                                  "LateSomites_K27ac", ChIP_suffix),
                                 H3K27me3 = paste0(ChIP_root, 
                                                   "LateSomites_K27me3", ChIP_suffix)),
                    Msomites = c(ATAC = paste0(ATAC_root, 
                                               "Mid_segmentation", ATAC_suffix),
                                 H3K4me3 = paste0(ChIP_root, 
                                                  "MidSomites_K4me3", ChIP_suffix),
                                 H3K27ac = paste0(ChIP_root, 
                                                  "MidSomites_K27ac", ChIP_suffix),
                                 H3K27me3 = paste0(ChIP_root, 
                                                   "MidSomites_K27me3", ChIP_suffix)),
                    PreHatch = c(ATAC = paste0(ATAC_root, 
                                               "Prehatching", ATAC_suffix),
                                 H3K4me3 = paste0(ChIP_root, 
                                                  "Prehatch_K4me3", ChIP_suffix),
                                 H3K27ac = paste0(ChIP_root, 
                                                  "Prehatch_K27ac", ChIP_suffix),
                                 H3K27me3 = paste0(ChIP_root, 
                                                   "Prehatch_K27me3", ChIP_suffix)),
                    Shield = c(ATAC = paste0(ATAC_root, 
                                             "Gastrula", ATAC_suffix),
                               H3K4me3 = paste0(ChIP_root, 
                                                "Shield_K4me3", ChIP_suffix),
                               H3K27ac = paste0(ChIP_root, 
                                                "Shield_K27ac", ChIP_suffix),
                               H3K27me3 = paste0(ChIP_root, 
                                                 "Shield_K27me3", ChIP_suffix)))
tracks <- lapply(track_files, function(x) lapply(x, import))

# Checking percentiles for winorize
F_atac <- ecdf(tracks$Dome$ATAC$score)
F_H3K4me3 <- ecdf(tracks$Dome$H3K4me3$score)
F_H3K27ac <- ecdf(tracks$Dome$H3K27ac$score)
F_H3K27me3 <- ecdf(tracks$Dome$H3K27me3$score)

F_atac(0.8)
F_H3K4me3(2)
F_H3K27ac(0.8)
F_H3K27me3(1.25)

sum(is.na(tracks$Dome$ATAC$score))
sum(is.na(tracks$Dome$H3K4me3$score))
sum(is.na(tracks$Dome$H3K27ac$score))
sum(is.na(tracks$Dome$H3K27me3$score))

segScoreMatrix <- ScoreMatrixList(windows = as(resize(windows_samples$Dome_10, #Resizes each region in windows_samples$Dome_10 to be 20,000 bp wide, keeping the original center fixed.
                                           20000, fix = "center"), # This means each region is now ±10 kb from its midpoint — very common when you want to plot coverage around key loci (like TSSs or promoters)
                                    Class = "GRanges"), # as(x, Class="GRanges") is to change the object class to GRanges
                       targets = tracks$Dome,
                       weight.col = "score",
                       bin.num = 200) # Each 20,000 bp window is divided into 200 equal-width bins → each bin is 100 bp.
                                      # The score in each bin (e.g., CAGE tag density) will be computed, resulting in a matrix of 200 values per region.
# output of 4 matrices because tracks$Dome has 4 elements inside: ATAC, H3K4me3, H3K27ac, H3K27me3
segScoreMatrix <- intersectScoreMatrixList(segScoreMatrix) 

scoreMat_segs <- windows_samples$Dome_10$name[
  as.integer(rownames(segScoreMatrix$ATAC))
  ]

paper_colors <- c("#A6CEE3", "#1F78B4",   "#33A02C",   "#B2DF8A",   "#E31A1C", 
                  "#FB9A99" ,   "#FF7F00", "#6A3D9A",   "#CAB2D6" )

save(segScoreMatrix, file = "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/Fig2B.Rdata")
load("/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/Fig2B.Rdata")

pdf(file.path(plot_path, "Figure2B_v2.pdf"), width = 5.197, height = 3.388)
multiHeatMatrix(segScoreMatrix, col = brewer.pal(9, "Blues"),
                xcoords = c(-20000, 20000), group = factor(scoreMat_segs),
                order = TRUE, group.col = paper_colors,
                cex.lab = .5, cex.axis = .5, cex.legend = .5,
                winsorize = c(0, 99))
dev.off()

sum(segScoreMatrix[is.na(segScoreMatrix)])
sum(is.infinite(segScoreMatrix))
summary(unlist(segScoreMatrix))

# v3
pdf(file.path(plot_path, "Figure2B_v3.pdf"), width = 5.197, height = 3.388)
multiHeatMatrix(segScoreMatrix, col = brewer.pal(9, "Blues"),
                xcoords = c(-20000, 20000), group = factor(scoreMat_segs),
                order = TRUE, group.col = paper_colors,
                cex.lab = .5, cex.axis = .5, cex.legend = .5,
                winsorize = c(0, 97.5)) # I change winorize for a better visualization
dev.off()

tiff(file.path(plot_path, "Figure2B_v3.tiff"),
     width = 5.197, height = 3.388, units = "in", res = 600, compression = "lzw")
multiHeatMatrix(segScoreMatrix, col = brewer.pal(9, "Blues"),
                xcoords = c(-20000, 20000), group = factor(scoreMat_segs),
                order = TRUE, group.col = paper_colors, cex.axis = 0,
                legend = FALSE, xlab = "",   cex.legend = .5,
                winsorize = c(0, 97.5)) # I change winorize for a better visualization
dev.off()

# v4
pdf(file.path(plot_path, "Figure2B_v4.pdf"), width = 5.197, height = 3.388)
multiHeatMatrix(segScoreMatrix, col = brewer.pal(9, "Blues"),
                xcoords = c(-20000, 20000), group = factor(scoreMat_segs),
                order = TRUE, group.col = paper_colors,
                cex.lab = .5, cex.axis = .5, cex.legend = .5,
                winsorize = c(0, 95)) # I change winorize for a better visualization
dev.off()

tiff(file.path(plot_path, "Figure2B_v4.tiff"),
     width = 5.197, height = 3.388, units = "in", res = 600, compression = "lzw")
multiHeatMatrix(segScoreMatrix, col = brewer.pal(9, "Blues"),
                xcoords = c(-20000, 20000), group = factor(scoreMat_segs),
                order = TRUE, group.col = paper_colors,
                cex.lab = .5, cex.axis = .5, cex.legend = .5,
                winsorize = c(0, 95)) # I change winorize for a better visualization
dev.off()

# Figure 2C - number of elements, coverage of genome, 
# enrichment analysis of the chromHMM states

perStageSegCoverage <- lapply(chromHMM_segs, function(x){
  allSegsSize <- sum(width(x))
  x %>% mutate(w = width(.)) %>% as.data.frame() %>% 
    group_by(name) %>% summarise(w = (sum(w) / allSegsSize) * 100) # For each stage, group by PADRE and compute percentage of size
}) %>% bind_rows(.id = "stage") # Merge the info in one DF (before we had a list with one element per stage). We'll have a row per combination stage-padre (nrow = 60)

save(perStageSegCoverage, file = "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/Fig2C.Rdata")

pdf(file.path(plot_path, "Figure2C.pdf"), height = 3, width = 3)
perStageSegCoverage %>% filter(name != "9") %>% # Exclude quiescent
  mutate(name = factor(as.vector(stage_names[name]), # Order PADREs and give name instead of number
                       levels = rev(as.vector(
                         stage_names[c(3, 6, 4, 5, 1, 10, 2, 7, 8)]))),
         stage = factor(str_remove(stage, "_10$"),
                        levels = c("Dome", "Shield", "Esomites", 
                                   "Msomites", "Lsomites", "PreHatch"))) %>%
  ggplot(aes(stage, w, fill = name)) + geom_col() + 
  scale_fill_manual(values = rev(paper_colors)) + 
  theme_classic(base_size = 8) +
  coord_flip() + labs(y = "Percentage of genome coverage [%]",
                      x = "Developmental stage",
                      fill = "Segment")
dev.off()

perStageSegCoveragePlot <- perStageSegCoverage %>% filter(name != "9") %>% # Exclude quiescent
  mutate(name = factor(as.vector(stage_names[name]), # Order PADREs and give name instead of number
                       levels = rev(as.vector(
                         stage_names[c(3, 6, 4, 5, 1, 10, 2, 7, 8)]))),
         stage = factor(str_remove(stage, "_10$"),
                        levels = c("Dome", "Shield", "Esomites", 
                                   "Msomites", "Lsomites", "PreHatch")))

levels(perStageSegCoveragePlot$stage) <- c("LB", "GA", "ES", "MS", "LS", "PH")

pdf(file.path(plot_path, "Figure2C_v2.pdf"), height = 2.38, width = 2.25)
perStageSegCoveragePlot %>%
  ggplot(aes(stage, w, fill = name)) + geom_col() + 
  scale_fill_manual(values = rev(paper_colors)) + 
  theme_classic(base_size = 8) +
  theme(legend.position = "none") +
  coord_flip() + labs(y = "Percentage of genome coverage [%]",
                      x = NULL)
dev.off()

# Figure 2D v1
pdf(file.path(plot_path, "Figure2D_v1.pdf"), height = 3, width = 4)
chromHMM_segs %>% lapply(as.data.frame) %>%
  bind_rows(.id = "stage") %>% # All elements of the list into one
  mutate(stage = factor(str_remove(stage, "_10$"),
                        levels = c("Dome", "Shield", "Esomites", 
                                   "Msomites", "Lsomites", "PreHatch"))) %>% # I added this to make prettier the name of the stages
  group_by(stage, name) %>% summarise(count = dplyr::n()) %>% # group by stage and PADRE and count how many per combination
  filter(!(name == "")) %>% ungroup() %>% 
  mutate(segment = as.vector(stage_names[name])) %>% # Add column with PADRE's names matching them with the correct number 
  mutate(segment = fct_reorder(factor(segment), count)) %>% # segment factor will be order based on the ascenting order of their corresponent counts
  ggplot(aes(segment, count)) + geom_boxplot() + 
  geom_jitter(aes(colour = stage), alpha = .5) + 
  scale_y_log10() + theme_bw(base_size = 8) +
  coord_flip() + annotation_logticks(sides = "b") + # This annotation adds log tick marks with diminishing spacing. These tick marks probably make sense only for base 10.
  labs(x = "Segment", y = "Total number", colour = "Developmental stage")
dev.off()

# Figure 2E
paper_colors <- c("#A6CEE3", "#1F78B4",   "#33A02C",   "#B2DF8A",   "#E31A1C", 
                  "#FB9A99" ,   "#FF7F00", "#6A3D9A",   "#CAB2D6" )

stage_names = c("EnhA", "OpenChr", "TssA1", "TssA2", "TssFlank2",
                "TssFlank1", "Bival", "PrC", "Quies", "EnhFlank")
names(stage_names) <- as.character(1:10)


# GTF object
TxDb.Carp <- makeTxDbFromGFF(
  "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/Cyprinus_carpio_carpio.Cypcar_WagV4.0.113.gtf")

#### Define PADREs
#stage_expression <- read_tsv(
#  "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/consensus_padres.featureCounts.txt", comment = "#") 
stage_expression <- read_tsv(
  "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/consensus_padresPermissive.featureCounts.txt", comment = "#") 

sub_genomes <- readxl::read_xlsx("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/CarpChromosomeSubgenomes.xlsx")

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
      # split(x, x$name): splits each object into sub-objects based on the "name" column (the state labels from ChromHMM, e.g. “Enhancer”, “Promoter”, etc.).
      # So after this, chromHMMSegmentsList becomes a list of lists:
                #outer list = each element of chromHMM_segs (each stage)
                #inner list = split segments grouped by their ChromHMM state names
              
chromHMMSegmentsList <- lapply(chromHMMSegmentsList, 
                               function(x){
                                 x[names(x)[c(10, 9, 8, 3, 2, 1, 7, 6, 4, 5)]]
                                 })
      #For each inner list (each PADRE) (x):
      #names(x) = the ChromHMM state names in whatever order they came from split.
      #names(x)[c(10, 9, 8, 3, 2, 1, 7, 6, 4, 5)] = reorders the names by that specific index order.
      #x[...] = selects and reorders the sublists accordingly.
      #Effectively, this reorders the ChromHMM state segments into a custom order, defined by those numeric indices.

fWrap <-  function(peaks, segments){  #fWrap takes:
  function(x, y){                               #peaks: GRanges object (ATAC-seq peaks).
    x[ peaks %over% segments[[y]] ] <- y        #segments: a list of ChromHMM state segments (reordered chromHMMSegmentsList[[nm]]).
    x                                           #It returns a function of (x, y):
  }                                             #peaks %over% segments[[y]]: gives a logical vector — for each peak, TRUE if it overlaps with state y.                
}                                               #x[ ... ] <- y: assigns the name y to all peaks overlapping with that state.

padres <- lapply(names(chromHMMSegmentsList), # For each nm (each ChromHMM segmentation dataset):
                        function(nm) {        # names(chromHMMSegmentsList[[nm]]): list of state names for this segmentation (like "Promoter", "Enhancer", etc.).
                          purrr::reduce(names( # purrr::reduce(...): applies the function sequentially over the state names:
                            chromHMMSegmentsList[[nm]]),
                            fWrap(peaks, 
                                  chromHMMSegmentsList[[nm]]), 
                            .init = vector(mode = "character", # start with a blank character vector the same length as number of peaks.
                                           length =             #On the first state y1, it assigns "y1" to all overlapping peaks.
                                             length(peaks)))    #On the next state y2, it assigns "y2" to all overlapping peaks — potentially overwriting previous labels.… and so on through all states.
                        })
# This code assigns each peak to a ChromHMM state by checking overlaps with ChromHMM segments, 
# using a custom order of states (from before). If a peak overlaps multiple states, 
# whichever state is encountered last in the ordering "wins". -> So it actualy
# The output (padres) is a list of vectors labeling all peaks for each ChromHMM dataset.

names(padres) <- names(chromHMMSegmentsList)

padres <- lapply(padres, function(x){ # Takes again the GRanges object and assign the PADREs names based on the coordinates
  tmp <- peaks
  tmp$name <- as.vector(stage_names[x])
  tmp
})
test <- padres %>% lapply(as.data.frame) %>%
  bind_rows(.id = "stage") %>% # All elements of the list into one
  mutate(stage = factor(str_remove(stage, "_10$"),
                        levels = c("Dome", "Shield", "Esomites", 
                                   "Msomites", "Lsomites", "PreHatch"))) %>% # I added this to make prettier the name of the stages
  group_by(stage, name) %>% summarise(count = dplyr::n()) %>% # group by stage and PADRE and count how many per combination
  filter(!(name == "")) %>% ungroup()

# Figure 2D v2

state_lookup <- setNames(names(stage_names), stage_names)

pre_padres <- padres %>% lapply(as.data.frame) %>%
  bind_rows(.id = "stage") %>% # All elements of the list into one
  mutate(stage = factor(str_remove(stage, "_10$"),
                        levels = c("Dome", "Shield", "Esomites", 
                                   "Msomites", "Lsomites", "PreHatch")))
levels(pre_padres$stage) <- c("Dome", "Shield", "Early somitogenesis", "Mid somitogenesis", "Late somitogenesis", "Prehatch")


stage_colors <- c(Dome = "#238443",
                  Shield = "#00BFC4", 
                  `Early somitogenesis` = "#A6CEE3", 
                  `Mid somitogenesis` = "#1F78B4", 
                  `Late somitogenesis` = "#08306B", 
                  `Prehatch` = "#6B3D2E")


pdf(file.path(plot_path, "Figure2D.pdf"), height = 3.388, width = 2.598) # Same colors as paper -> no legend 
pre_padres %>% # I added this to make prettier the name of the stages
  group_by(stage, name) %>% summarise(count = dplyr::n()) %>% # group by stage and PADRE and count how many per combination
  filter(!(name == "")) %>% ungroup() %>% 
  mutate(segment = as.vector(state_lookup[name])) %>% # Add column with PADRE's names matching them with the correct number 
  mutate(segment = fct_reorder(factor(segment), count)) %>% # segment factor will be order based on the ascenting order of their corresponent counts
  ggplot(aes(segment, count)) + geom_boxplot(outlier.shape = NA) + 
  geom_jitter(aes(colour = stage), alpha = .5) + 
  scale_y_log10() + theme_bw(base_size = 7) +
  theme_classic()+
  theme(legend.position= "none", legend.title = element_blank(), legend.direction = "vertical") +
  coord_flip() + annotation_logticks(sides = "b") + # This annotation adds log tick marks with diminishing spacing. These tick marks probably make sense only for base 10.
  labs(x = "Segment", y = "Total number") + 
  scale_x_discrete(labels = setNames(names(state_lookup), state_lookup)) +
  scale_color_manual(values = stage_colors) +
  guides(color = guide_legend(nrow = 1))  # force 1-row legend
  
dev.off()


pdf(file.path(plot_path, "Figure2D_v5_legend.pdf"), height = 3.388, width = 2.598)
padres %>% lapply(as.data.frame) %>%
  bind_rows(.id = "stage") %>% # All elements of the list into one
  mutate(stage = factor(str_remove(stage, "_10$"),
                        levels = c("Dome", "Shield", "Esomites", 
                                   "Msomites", "Lsomites", "PreHatch"))) %>% # I added this to make prettier the name of the stages
  group_by(stage, name) %>% summarise(count = dplyr::n()) %>% # group by stage and PADRE and count how many per combination
  filter(!(name == "")) %>% ungroup() %>% 
  mutate(segment = as.vector(state_lookup[name])) %>% # Add column with PADRE's names matching them with the correct number 
  mutate(segment = fct_reorder(factor(segment), count)) %>% # segment factor will be order based on the ascenting order of their corresponent counts
  ggplot(aes(segment, count)) + geom_boxplot(outlier.shape = NA) + 
  geom_jitter(aes(colour = stage), alpha = .5) + 
  scale_y_log10() + theme_bw(base_size = 8) +
  coord_flip() + annotation_logticks(sides = "b") + # This annotation adds log tick marks with diminishing spacing. These tick marks probably make sense only for base 10.
  labs(x = "Segment", y = "Total number", colour = "Developmental stage") + 
  scale_color_manual(values = stage_colors) +
  scale_x_discrete(labels = setNames(names(state_lookup), state_lookup))
dev.off()

# CAGE data, tag clusters
CAGEobj <- readRDS("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/carpCAGEexp.rds")

cage_tag_clusters <- lapply(tagClustersGR(CAGEobj), function(x) {
  seqlevels(x) <- seqlevels(BSgenome.Ccarpio.Ensembl.WagV4.0)
  seqinfo(x) <- seqinfo(BSgenome.Ccarpio.Ensembl.WagV4.0)
  x
})

cage_tag_clusters <- cage_tag_clusters[c(3, 5, 7, 6, 8, 4)]
names(cage_tag_clusters) <- names(chromHMM_segs)

cage_cre <- mapply(subsetByOverlaps, padres, cage_tag_clusters)

save(cage_cre, file = "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/Fig2E.Rdata")
load("/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/Fig2E.Rdata")

pdf(file.path(plot_path, "Figure2E_permissive.pdf"), height = 3, width = 5)
cage_cre %>% bind_ranges(.id = "stage") %>% as.data.frame() %>% 
  mutate(stage =  factor(str_remove(stage, "_10$"),
                         levels = c("Dome", "Shield", "Esomites", 
                                    "Msomites", "Lsomites", "PreHatch")),
         name = factor(name, 
                       levels = rev(as.vector(
                         stage_names[c(3, 6, 4, 5, 1, 10, 2, 7, 8, 9)])))) %>%
  ggplot(aes(stage, fill = name)) + 
  geom_bar() + theme_minimal() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = rev(c(paper_colors, "#A1A2A3"))) +
  labs(x = "Developmental stage", y = "Number of PADREs", 
       fill = "Segments")
dev.off()

cage_cre_plot <- cage_cre %>% bind_ranges(.id = "stage") %>% as.data.frame() %>% 
  mutate(stage =  factor(str_remove(stage, "_10$"),
                         levels = c("Dome", "Shield", "Esomites", 
                                    "Msomites", "Lsomites", "PreHatch")),
         name = factor(name, 
                       levels = rev(as.vector(
                         stage_names[c(3, 6, 4, 5, 1, 10, 2, 7, 8, 9)]))))

levels(cage_cre_plot$stage) <- c("LB", "GA", "ES", "MS", "LS", "PH")

pdf(file.path(plot_path, "Figure2E_permissive_v2.pdf"), height = 2.38, width = 2.475)
cage_cre_plot %>%
  ggplot(aes(stage, fill = name)) + 
  geom_bar() + theme_minimal() + 
  theme(axis.text.x = element_text(hjust = 1, size = 7), legend.position = "none",
        axis.text.y  = element_text(size = 6),   # tick labels
        axis.title.y = element_text(size = 7)) +
  scale_fill_manual(values = rev(c(paper_colors, "#A1A2A3"))) +
  labs(x = NULL, y = "Number of PADREs")
dev.off()

pdf(file.path(plot_path, "Figure2G.pdf"), height = 2.259, width = 3.199) # Adjust size
cage_cre_plot %>%
  ggplot(aes(stage, fill = name)) + 
  geom_bar() + theme_minimal() + 
  theme_classic()+
  theme(axis.text.x = element_text(hjust = 1, size = 7), legend.position = "none",
        axis.text.y  = element_text(size = 6),   # tick labels
        axis.title.y = element_text(size = 7)) +
  scale_fill_manual(values = rev(c(paper_colors, "#A1A2A3"))) +
  labs(x = NULL, y = "Number of PADREs")
dev.off()

# Figure 2F: Conservation analysis

gerp_carp <- import("/home/Public/damir/genome_alignments/carp_croage_phastCons.bigWig") # score columns represents conservation strength per region

namedPadres <- lapply(padres, function(x) x$name) %>% bind_rows()
padresGR <- peaks
mcols(padresGR) <- namedPadres #mcols stands for metadata columns

padreCons <- peaks %>% group_by_overlaps(gerp_carp) %>% 
  summarise(cons = mean(score)) #For each peak, it computes the mean GERP conservation score (score) from the overlapping gerp_carp regions.

calculateCons <- cbind(mcols(padresGR)[padreCons$query, ],
                       cons = padreCons$cons)

save(calculateCons, file = "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/Fig2F.Rdata")
#load("/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/Fig2F.Rdata")

pdf(file.path(plot_path, "Figure2F.pdf"), height = 3.5, width = 10.5)
calculateCons %>% as.data.frame %>% 
  mutate(cons = DescTools::Winsorize(cons)) %>% # default: probs = c(0.05, 0.95)--> outliers outside this range will go to 0.05 or 0.95 value (the closest one)
  pivot_longer(-cons, values_to = "state", names_to = "stage") %>%
  mutate(stage = factor(stage, levels =  c("Dome_10", "Shield_10", 
                                           "Esomites_10", "Msomites_10", 
                                           "Lsomites_10", "PreHatch_10")),
          stage = factor(str_remove(stage, "_10$"),
                        levels = c("Dome", "Shield", "Esomites", 
                                   "Msomites", "Lsomites", "PreHatch")),
         state = factor(state, levels = stage_names[
           c(3, 6, 4, 5, 1, 10, 2, 7, 8, 9)])) %>%
  group_by(state, stage) %>% drop_na() %>%
  ggplot(aes(state, cons, fill = stage)) + 
  geom_boxplot() + 
  theme_classic() + 
  scale_fill_manual(values = paper_colors)  + 
  scale_y_continuous(limits=c(0,1.25), breaks=seq(0,1, by = 0.25))
dev.off()


calculateConsPlot <- calculateCons %>% as.data.frame %>% 
  mutate(cons = DescTools::Winsorize(cons)) %>% # default: probs = c(0.05, 0.95)--> outliers outside this range will go to 0.05 or 0.95 value (the closest one)
  pivot_longer(-cons, values_to = "state", names_to = "stage") %>%
  mutate(stage = factor(stage, levels =  c("Dome_10", "Shield_10", 
                                           "Esomites_10", "Msomites_10", 
                                           "Lsomites_10", "PreHatch_10")),
          stage = factor(str_remove(stage, "_10$"),
                        levels = c("Dome", "Shield", "Esomites", 
                                   "Msomites", "Lsomites", "PreHatch")),
         state = factor(state, levels = stage_names[
           c(3, 6, 4, 5, 1, 10, 2, 7, 8, 9)])) %>%
    filter(!str_detect(state, "Flank")) 


levels(calculateConsPlot$stage) <- c("Dome", "Shield", "Early somitogenesis", "Mid somitogenesis", "Late somitogenesis", "Prehatch")
           
#pdf(file.path(plot_path, "Figure2F_v2.pdf"), height = 2.38, width = 5)
#calculateConsPlot %>%
#  group_by(state, stage) %>% drop_na() %>%
#  ggplot(aes(state, cons, fill = stage)) + 
#  geom_boxplot(outlier.size = 0.5, size = 0.3) + 
#  theme_bw() + 
#  theme(axis.title.x = element_blank())+
#  scale_fill_manual(values = paper_colors)  + 
#  scale_y_continuous(limits=c(0,1.25), breaks=seq(0,1, by = 0.25))
#dev.off()

pdf(file.path(plot_path, "Figure2F_v3.pdf"), height = 2.38, width = 5) # Same colors as in FigD
calculateConsPlot %>%
  group_by(state, stage) %>% drop_na() %>%
  ggplot(aes(state, cons, fill = stage)) +
  geom_boxplot(outlier.size = 0.5, size = 0.3, alpha = 0.8) +
  theme_classic() +
  theme(axis.title.x = element_blank())+
  scale_fill_manual(values = stage_colors)  +
  scale_y_continuous(limits=c(0,1.25), breaks=seq(0,1, by = 0.25))
dev.off()

pdf(file.path(plot_path, "Figure2F_v4.pdf"), height = 4, width = 5) # Axes switched
calculateConsPlot %>%
  group_by(state, stage) %>% drop_na() %>%
  ggplot(aes(state, cons, fill = stage)) +
  geom_boxplot(outlier.size = 0.5, size = 0.3, alpha = 0.8) +
  coord_flip() +
  theme_classic() +
  theme(axis.title.y = element_blank()) +
  scale_x_discrete(limits = rev) +
  scale_fill_manual(values = stage_colors) +
  scale_y_continuous(limits = c(0, 1.25), breaks = seq(0, 1, by = 0.25))
dev.off()

# Figure 2G: JSD symmetric heatmap
a_peaks <- padres$Dome_10[which(padres$Dome_10$subgenome == "A")] # 122002
b_peaks <- padres$Dome_10[which(padres$Dome_10$subgenome == "B")] # 132274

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
fe_peaks <- tpm_peaks %>% mutate(across(contains("total"), ~ .x / mean(.x))) # Divide by mean to have relative ratio

# Prepare JSD matrix
rownames(fe_peaks) <- fe_peaks$Geneid
total_tpm <- fe_peaks %>% select(contains("total"))
jsd_matrix <- t(as.matrix(total_tpm)) # JSD function calculated divergence between rows, so the stages have to be rows instead of columns
jsd_div <- JSD(jsd_matrix, est.prob = "empirical") # Rows need to sum 1. We can do it manually and use "est.prob = NULL" or just use our counts and use "est.prob = empirical", which divides the counts by rowSums internally

stages <- sub("\\.mLb.*", "", colnames(total_tpm)) # Extract stages names
colnames(jsd_div) <- c("Esomites", "Shield", "Dome", "Lsomites", "Msomites", "PreHatch")
rownames(jsd_div) <- c("Esomites", "Shield", "Dome", "Lsomites", "Msomites", "PreHatch")

# Filter lower triangle (including diagonal if desired)
jsd_tri <- as.data.frame(as.table(as.matrix(jsd_div))) 
jsd_tri_all <- jsd_tri %>%
  dplyr::rename(Stage1 = Var1, Stage2 = Var2, JSD = Freq) %>%
  mutate(Stage1 = factor(Stage1, levels = c("Dome", "Shield", "Esomites", "Msomites", "Lsomites", "PreHatch")),
         Stage2 = factor(Stage2, levels = c("Dome", "Shield", "Esomites", "Msomites", "Lsomites", "PreHatch"))) %>%
  arrange(Stage1, Stage2) %>%
  filter(as.integer(Stage1) > as.integer(Stage2)) 

levels(jsd_tri_all$Stage1) <- c("LB", "GA", "ES", "MS", "LS", "PH")
levels(jsd_tri_all$Stage2) <- c("LB", "GA", "ES", "MS", "LS", "PH")

# Plot with ggplot
pdf(file.path(plot_path, "Figure2G_all.pdf"), height = 3, width = 4)
ggplot(jsd_tri_all, aes(x = Stage2, y = Stage1, fill = JSD)) +
  geom_tile(color = "black", size = 0.3) +
  scale_fill_gradient2(
    low = "#b2182b", mid = "#f7f7f7", high = "#2166ac",
    midpoint = mean(jsd_tri$JSD),
    name = "Jensen-Shannon distance"
  ) +
  coord_fixed() +
  theme_minimal() +
  labs(x = NULL, y = NULL, title = "Jensen-Shannon Divergence Between Stages") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
    axis.text.y = element_text(size =8),
    axis.title = element_text(size = 9),
    plot.title = element_text(size = 9, hjust = 0.5),
    legend.title = element_text(size = 9),
    legend.text  = element_text(size = 8),
    panel.grid = element_blank()
  )
  dev.off()

pdf(file.path(plot_path, "Figure2G_all_v2.pdf"), height = 2.38, width = 3)
ggplot(jsd_tri_all, aes(x = Stage2, y = Stage1, fill = JSD)) +
  geom_tile(color = "black", size = 0.3) +
  scale_fill_gradient2(
    low = "#b2182b", mid = "#f7f7f7", high = "#2166ac",
    midpoint = mean(jsd_tri$JSD),
    name = "JSD"
  ) +
  coord_fixed() +
  theme_minimal() +
  labs(x = NULL, y = NULL, title = NULL) +
  theme(
    axis.text.x = element_text(hjust = 1, vjust = 1, size = 8),
    axis.text.y = element_text(size =8),
    panel.grid = element_blank()
  )
  dev.off()

# Re do it for each subgenome
#### A ####
# Filter by subgenome A
fe_A <- fe_peaks %>% filter(subgenome == "A")

# Prepare JSD matrix
total_tpm <- fe_A %>% select(contains("total"))
jsd_matrix <- t(as.matrix(total_tpm)) # JSD function calculated divergence between rows, so the stages have to be rows instead of columns
dim(jsd_matrix)
jsd_div <- JSD(jsd_matrix, est.prob = "empirical") # Rows need to sum 1. We can do it manually and use "est.prob = NULL" or just use our counts and use "est.prob = empirical", which divides the counts by rowSums internally

stages <- sub("\\.mLb.*", "", colnames(total_tpm)) # Extract stages names
colnames(jsd_div) <- c("Esomites", "Shield", "Dome", "Lsomites", "Msomites", "PreHatch")
rownames(jsd_div) <- c("Esomites", "Shield", "Dome", "Lsomites", "Msomites", "PreHatch")

# Convert your symmetric matrix to a long format
jsd_long <- as.data.frame(as.table(as.matrix(jsd_div)))

# Rename columns for clarity
colnames(jsd_long) <- c("Stage1", "Stage2", "JSD")

# Filter lower triangle (including diagonal if desired)
jsd_tri_A <- jsd_long %>%
  mutate(Stage1 = factor(Stage1, levels = c("Dome", "Shield", "Esomites", "Msomites", "Lsomites", "PreHatch")),
         Stage2 = factor(Stage2, levels = c("Dome", "Shield", "Esomites", "Msomites", "Lsomites", "PreHatch"))) %>%
  arrange(Stage1, Stage2) %>%
  filter(as.integer(Stage1) > as.integer(Stage2))

# Plot with ggplot
pdf(file.path(plot_path, "Figure2G_A.pdf"), height = 3, width = 4)
ggplot(jsd_tri_A, aes(x = Stage2, y = Stage1, fill = JSD)) +
  geom_tile(color = "black", size = 0.3) +
  scale_fill_gradient2(
    low = "#b2182b", mid = "#f7f7f7", high = "#2166ac",
    midpoint = mean(jsd_tri$JSD),
    name = "Jensen-Shannon distance"
  ) +
  coord_fixed() +
  theme_minimal() +
  labs(x = NULL, y = NULL, title = "Jensen-Shannon Divergence Between Stages in subgenome A") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
    axis.text.y = element_text(size =8),
    axis.title = element_text(size = 9),
    plot.title = element_text(size = 7, hjust = 0.5),
    legend.title = element_text(size = 9),
    legend.text  = element_text(size = 8),
    panel.grid = element_blank()
  )
dev.off()

  #### B ####
# Filter by subgenome B
fe_B <- fe_peaks %>% filter(subgenome == "B")

# Prepare JSD matrix
total_tpm <- fe_B %>% select(contains("total"))
jsd_matrix <- t(as.matrix(total_tpm)) # JSD function calculated divergence between rows, so the stages have to be rows instead of columns
dim(jsd_matrix)
jsd_div <- JSD(jsd_matrix, est.prob = "empirical") # Rows need to sum 1. We can do it manually and use "est.prob = NULL" or just use our counts and use "est.prob = empirical", which divides the counts by rowSums internally

stages <- sub("\\.mLb.*", "", colnames(total_tpm)) # Extract stages names
colnames(jsd_div) <- c("Esomites", "Shield", "Dome", "Lsomites", "Msomites", "PreHatch")
rownames(jsd_div) <- c("Esomites", "Shield", "Dome", "Lsomites", "Msomites", "PreHatch")


# Convert your symmetric matrix to a long format
jsd_long <- as.data.frame(as.table(as.matrix(jsd_div)))

# Rename columns for clarity
colnames(jsd_long) <- c("Stage1", "Stage2", "JSD")

# Filter lower triangle (including diagonal if desired)
jsd_tri_B <- jsd_long %>%
  mutate(Stage1 = factor(Stage1, levels = c("Dome", "Shield", "Esomites", "Msomites", "Lsomites", "PreHatch")),
         Stage2 = factor(Stage2, levels = c("Dome", "Shield", "Esomites", "Msomites", "Lsomites", "PreHatch"))) %>%
  arrange(Stage1, Stage2) %>%
  filter(as.integer(Stage1) > as.integer(Stage2))

# Plot with ggplot
pdf(file.path(plot_path, "Figure2G_B.pdf"), height = 3, width = 4)
ggplot(jsd_tri_B, aes(x = Stage2, y = Stage1, fill = JSD)) +
  geom_tile(color = "black", size = 0.3) +
  scale_fill_gradient2(
    low = "#b2182b", mid = "#f7f7f7", high = "#2166ac",
    midpoint = mean(jsd_tri$JSD),
    name = "Jensen-Shannon distance"
  ) +
  coord_fixed() +
  theme_minimal() +
  labs(x = NULL, y = NULL, title = "Jensen-Shannon Divergence Between Stages in subgenome B") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
    axis.text.y = element_text(size =8),
    axis.title = element_text(size = 9),
    plot.title = element_text(size = 7, hjust = 0.5),
    legend.title = element_text(size = 9),
    legend.text  = element_text(size = 8),
    panel.grid = element_blank()
  )
  dev.off()


# Save environment
save.image(file = "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/Figure2.RData")

# Export bed files for IGV
#load("/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/Fig2D_v2.Rdata")

#all_bed <- lapply(names(padres), function(nm) {
#  gr <- padres[[nm]]
#  gr$stage <- nm
#  gr
#}) %>% do.call(c, .)
#
#export(all_bed, "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/bedFiles/all_stages.bed", format = "BED")


#mapply(function(gr, nm) {
#  export(gr, file.path("/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/bedFiles", paste0(nm, ".bed")), format = "BED")
#}, padres, names(padres))

# Convert each GRanges to a data.frame with genomic coordinates + name
padres_df <- lapply(names(padres), function(stage) {
  df <- as.data.frame(padres[[stage]])
  df$stage <- stage
  df
}) %>% bind_rows()


state_colors <- c(
  EnhA      = "#E31A1C",  
  OpenChr   = "#FF7F00",  
  TssA1     = "#A6CEE3",  
  TssA2     = "#33A02C",  
  TssFlank1 = "#1F78B4",  
  TssFlank2 = "#B2DF8A",  
  Bival     = "#6A3D9A",  
  PrC       = "#CAB2D6",  
  Quies     = "#A1A2A3",  
  EnhFlank  = "#FB9A99"   
)

padres_df$itemRgb <- state_colors[padres_df$name]

padres_df_cols <- padres_df %>%
      GRanges() %>%
      select(name, stage, itemRgb) %>%
      mutate(score = 0, thickStart = start, thickEnd = end) %>%
      select(score, thickStart, thickEnd, name, itemRgb, stage) %>%
      filter(seqnames != "MT") # Because these chromosomes don't appear in our fasta file -> We will have problems to transform to BigBed


padres_by_stage <- split(padres_df_cols, padres_df_cols$stage)


# Set a folder to save BEDs
bed_folder <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/bedFiles"
dir.create(bed_folder, showWarnings = FALSE)

# Export each stage
lapply(names(padres_by_stage), function(stage_name) {
  gr <- padres_by_stage[[stage_name]]
  bed_file <- file.path(bed_folder, paste0(stage_name, ".bed"))
  export(gr, bed_file, format = "BED")
})

# Finding dynamic PADREs across stages
# Count unique segment names per peak
#dynamic_padres <- padres_df_cols %>%
#  group_by(Geneid) %>%
#  summarize(num_segments = n_distinct(name),
#            segments = paste(unique(name), collapse = ",")) %>%
#  filter(num_segments > 1)
#
#dynamic_gr <- padres_df %>%
#  filter(Geneid %in% dynamic_padres$Geneid) %>%
#  makeGRangesFromDataFrame(keep.extra.columns = TRUE)
#
#
#dynamic_by_stage <- split(dynamic_gr_cols, dynamic_gr_cols$stage)
#
## Export each stage
#lapply(names(dynamic_by_stage), function(stage_name) {
#  gr <- dynamic_by_stage[[stage_name]]
#  bed_file <- file.path(bed_folder, paste0(stage_name, "_dynamic.bed"))
#  export(gr, bed_file, format = "BED")
#})



## Genome Browser plot

# Upload carp genome
TxDb.Carp.WagV4.0 <- makeTxDbFromGFF(
  "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/Cyprinus_carpio_carpio.Cypcar_WagV4.0.113.gtf")

sox2 <- genes(TxDb.Carp.WagV4.0) %>%
  subsetByOverlaps(GRanges("CAJNDQ010000044.1", IRanges(17446980, 17448509), strand = "+"))

# Prepare ChromHMM bed files
chromHMM_segs <- lapply(chromHMM_segs, function(segs) { # Assign PADREs name to the corresponding number for coloring
  segs$name <- stage_names[as.numeric(segs$name)]
  segs
})

lapply(names(chromHMM_segs), function(stage_name) {
  gr <- chromHMM_segs[[stage_name]]
  bed_file <- file.path("/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/bedFiles/ChromHMM", paste0(stage_name, "_ChromHMM.bed"))
  export(gr, bed_file, format = "BED")
})


# ---- Input files ----
genome <- "Cyprinus_carpio_carpio.Cypcar_WagV4.0.113"
chr <- "CAJNDQ010000044.1"
start <- 17420033
end <- 17460243

# Paths 
padresBedPath <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/bedFiles"
padresBedFiles <- c(
  "Dome_10_sorted.bed",
  "Shield_10_sorted.bed",
  "Esomites_10_sorted.bed",
  "Msomites_10_sorted.bed",
  "Lsomites_10_sorted.bed",
  "PreHatch_10_sorted.bed"
)
chromHMMBedPath <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/bedFiles/ChromHMM"
chromHMMBedFiles <- c(
  "Dome_10_ChromHMM.bed",
  "Shield_10_ChromHMM.bed",
  "Esomites_10_ChromHMM.bed",
  "Msomites_10_ChromHMM.bed",
  "Lsomites_10_ChromHMM.bed",
  "PreHatch_10_ChromHMM.bed"
)


# ---- Function to create BED-based AnnotationTracks ----
makeBedTrack <- function(path, bed) {
  dat <- import(file.path(path, bed), which = GRanges(chr, IRanges(start, end)))
  strand(dat) <- "*"
  
  # Assign colors based on the "name" field in the BED file
  dat$fill <- colors[as.character(dat$name)]
  
  AnnotationTrack(
    range = dat,
    genome = genome,
    name = ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Dome"), "LB",
              ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Shield"), "GA",
                ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Esomites"), "ES",
                  ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Msomites"), "MS",
                    ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Lsomites"), "LS",
                      ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "PreHatch"), "PH", NA)))))), 
    chromosome = chr,
    stacking = "dense",
    fill = dat$fill,
    col = NA,
    height = 0.5
  )
}
# Assign colours per chromatin states
colors <- c(
  EnhA      = "#E31A1C",  
  OpenChr   = "#FF7F00",  
  TssA1     = "#A6CEE3",  
  TssA2     = "#33A02C",  
  TssFlank1 = "#1F78B4",  
  TssFlank2 = "#B2DF8A",  
  Bival     = "#6A3D9A",  
  PrC       = "#CAB2D6",  
  Quies     = "#A1A2A3",  
  EnhFlank  = "#FB9A99"
)

# Create bed tracks
options(ucscChromosomeNames=FALSE)

padresbedTracks <- lapply(padresBedFiles, function(bed) {
  makeBedTrack(padresBedPath, bed)
})

chromHMMbedTracks <- lapply(chromHMMBedFiles, function(bed) {
  makeBedTrack(chromHMMBedPath, bed)
})


# ---- Genome axis ----
# ---- Axis and Gene tracks ----
axisTrack <- GenomeAxisTrack(
  name = "Chr CAJNDQ010000044.1:17420033-17460243",
  height = 0.5)


genMod <- GeneRegionTrack(
  TxDb.Carp.WagV4.0,
  chromosome = "CAJNDQ010000044.1",
  start = start(sox2),
  end = end(sox2),
  strand = "+",
  gene_id = "ENSCCRG00000081265",
  name = "",
  showId = FALSE,                   # display "SOX2" label
  #geneSymbol = TRUE,
  transcriptAnnotation = "symbol",  # annotate transcripts
  stacking = "squish",     # avoid overlapping transcripts
  collapseTranscripts = "longest",
  col.line = "gray40"                   
)
#geneTrack <- GeneRegionTrack(
#  TxDb.Carp.WagV4.0,
#  chromosome = chr, start = start, end = end, strand = "+",
#  name = "SOX2",
#  collapseTranscripts = TRUE,
#  transcriptAnnotation = "symbol",
#)
# ---- Group Track titles ----
chromHMM_label <- DataTrack(
  data = numeric(0),
  name = "ChromHMM",
  ylim = c(0,1),
  col.axis = NA,
  col.title = "black",
  background.title = "white"
)

PADREs_label <- DataTrack(
  data = numeric(0),
  name = "PADREs",
  ylim = c(0,1),
  col.axis = NA,
  col.title = "black",
  background.title = "white"
)

# ---- Final track list ----
all_tracks <- c(
  list(axisTrack, genMod,
       chromHMM_label),     # section header
  chromHMMbedTracks,
  list(PADREs_label),       # section header
  padresbedTracks
)

#pdf(file.path(plot_path, "browserScreenshot_v3.pdf"), width = 5, height = 6, useDingbats = FALSE)
#plotTracks(
#  all_tracks,
#  from = start, to = end,
#  chromosome = chr,
#  sizes = c(0.1, 0.2, 0.15, rep(0.4, length(chromHMMbedTracks)),
#            0.15, rep(0.4, length(padresbedTracks))),
#  background.title = "white",
#  col.title = "black",
#  fontcolor.title = "black",
#  cex.title = 0.5,
#  cex.axis = 0.5,
#  shape = "box",
#  just.group = "above",
#  col.axis = "black",
#  col.line = NA
#)
#dev.off()

# ---- Combine and plot ----
pdf(file.path(plot_path, "browserScreenshot_v2.pdf"), height = 4, width = 3)
plotTracks(
  all_tracks,
  from = start, to = end,
  chromosome = chr,
  sizes = c(0.1, 0.1, 0.05, rep(0.05, length(chromHMMbedTracks)),
            0.05, rep(0.05, length(padresbedTracks))),
  background.title = "white",
  col.title = "black",
  cex.title = 0.6,
  fontcolor.title = "black",
  cex.title = 0.5,
  cex.axis = 0.5,
  shape = "box",
  just.group = "above",
  col.axis = "black",
  col.line = NA
)
dev.off()




#---------------------------------------------
#library(Gviz)
#library(rtracklayer)
#library(GenomicRanges)
#library(tidyverse)
#library(txdbmaker)
#
## ---- Genome and region ----
#genome <- "Cyprinus_carpio_carpio.Cypcar_WagV4.0.113"
#chr <- "CAJNDQ010000044.1"
#start <- 17420033
#end <- 17460243
#
## ---- Colors per chromatin state ----
#colors <- c(
#  EnhA      = "#E31A1C",  
#  OpenChr   = "#FF7F00",  
#  TssA1     = "#A6CEE3",  
#  TssA2     = "#33A02C",  
#  TssFlank1 = "#1F78B4",  
#  TssFlank2 = "#B2DF8A",  
#  Bival     = "#6A3D9A",  
#  PrC       = "#CAB2D6",  
#  Quies     = "#A1A2A3",  
#  EnhFlank  = "#FB9A99"
#)
#
## ---- Import SOX2 locus ----
#TxDb.Carp.WagV4.0 <- makeTxDbFromGFF(
#  "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/Cyprinus_carpio_carpio.Cypcar_WagV4.0.113.gtf")
#
#sox2 <- genes(TxDb.Carp.WagV4.0) %>%
#  subsetByOverlaps(GRanges(chr, IRanges(17446980, 17448509), strand = "+"))

# ---- Helper function to make BED-based tracks ----
#makeBedTrack <- function(path, bed) {
#  dat <- import(file.path(path, bed), which = GRanges(chr, IRanges(start, end)))
#  strand(dat) <- "*"                   # remove orientation arrows
#  dat$fill <- ifelse(dat$name %in% names(colors),
#                     colors[dat$name], "#CCCCCC")
#  
#  AnnotationTrack(
#    range = dat,
#    genome = genome,
#    name = ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Dome"), "LB",
#              ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Shield"), "GA",
#                ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Esomites"), "ES",
#                  ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Msomites"), "MS",
#                    ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Lsomites"), "LS",
#                      ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "PreHatch"), "PH", NA)))))), 
#    chromosome = chr,
#    stacking = "dense",
#    fill = dat$fill,
#    col = NA,
#    height = 0.5
#  )
#}
#
## ---- File paths ----
#padresBedPath <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/bedFiles"
#chromHMMBedPath <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/bedFiles/ChromHMM"
#
#padresBedFiles <- c(
#  "Dome_10_sorted.bed",
#  "Shield_10_sorted.bed",
#  "Esomites_10_sorted.bed",
#  "Lsomites_10_sorted.bed",
#  "Msomites_10_sorted.bed",
#  "PreHatch_10_sorted.bed"
#)
#
#chromHMMBedFiles <- c(
#  "Dome_10_ChromHMM.bed",
#  "Shield_10_ChromHMM.bed",
#  "Esomites_10_ChromHMM.bed",
#  "Lsomites_10_ChromHMM.bed",
#  "Msomites_10_ChromHMM.bed",
#  "PreHatch_10_ChromHMM.bed"
#)

#stage_names <- c("Dome", "Shield", "ES", "LS", "MS", "PH")
#
## ---- Create stage-specific tracks ----
#options(ucscChromosomeNames = FALSE)
#padresbedTracks <- lapply(padresBedFiles, function(bed) {
#  makeBedTrack(padresBedPath, bed)
#})
#
#chromHMMbedTracks <- lapply(chromHMMBedFiles, function(bed) {
#  makeBedTrack(chromHMMBedPath, bed)
#})
#
#
## ---- Compact genome axis and gene track ----
#axisTrack <- GenomeAxisTrack(
#  name = "", col = "gray40", col.axis = "gray40", col.line = "gray40", littleTicks = TRUE)
#
#geneTrack <- GeneRegionTrack(
#  TxDb.Carp.WagV4.0,
#  chromosome = chr,
#  start = start,
#  end = end,
#  strand = "+",
#  name = "SOX2",
#  fill = "black",
#  col.line = NA,
#  collapseTranscripts = TRUE,
#  transcriptAnnotation = "symbol",
#  fontcolor.feature = "black"
#)

# ---- Create section header tracks ----
#chromHMM_label <- DataTrack(data = numeric(0), name = "ChromHMM", ylim = c(0,1),
#                            col.axis = NA, col.title = "black", background.title = "white")
#
#PADREs_label <- DataTrack(data = numeric(0), name = "PADREs", ylim = c(0,1),
#                          col.axis = NA, col.title = "black", background.title = "white")
#
## ---- Combine tracks in pairs per stage ----
#paired_tracks <- unlist(Map(function(ch, pa) list(ch, pa), chromHMMbedTracks, padresbedTracks), recursive = FALSE)
#
#all_tracks <- c(
#  list(axisTrack, geneTrack, chromHMM_label),
#  paired_tracks,
#  list(PADREs_label)
#)
#
## ---- Plot ----
#plot_path <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure2/plots"
#pdf(file.path(plot_path, "browserScreenshot_paired_v1.pdf"), width = 5, height = 8, useDingbats = FALSE)
#plotTracks(
#  all_tracks,
#  from = start, to = end,
#  chromosome = chr,
#  sizes = c(0.1, 0.2, 0.15, rep(0.35, length(paired_tracks)), 0.15),
#  background.title = "white",
#  col.title = "black",
#  fontcolor.title = "black",
#  cex.title = 0.6,
#  cex.axis = 0.6,
#  shape = "box",
#  just.group = "above",
#  col.axis = "black",
#  col.line = NA
#)
#dev.off()



#seqlevelsStyle(TxDb.Carp.WagV4.0) <- "UCSC"

# SOX2 info: CAJNDQ010000044.1:17446980-17448509
#sox2 <- genes(TxDb.Carp.WagV4.0) %>%
#  subsetByOverlaps(GRanges("CAJNDQ010000044.1", IRanges(17446980, 17448509), strand = "+"))
#
#padres_by_stage # List with PADREs in each stage- It already contains the column with the colors
#chromHMM_segs # List with chromHMM in each stage
#
#chromHMM_segs <- lapply(chromHMM_segs, function(segs) { # Assign PADREs name to the corresponding number for coloring
#  segs$name <- stage_names[as.numeric(segs$name)]
#  segs
#})
#
#names(padres_by_stage) <- c("LB", "ES", "LS", "MS", "PH", "GA")
#names(chromHMM_segs) <- c("LB", "ES", "LS", "MS", "PH", "GA")
#
#options(ucscChromosomeNames = FALSE) # Because out chr names are not in UCSC format
#gTrack <- GenomeAxisTrack(
#  name = "",                     # no title
#  col = "gray30",                # axis line
#  col.line = "gray30",           # tick marks
#  col.axis = "gray30",           # axis text
#  lwd = 1.5,                     # thicker line
#  littleTicks = TRUE,            # fine ticks
#  scale = 0.75,                  # text size scaling
#  fontcolor = "gray30"
#)
##tx_all <- transcripts(TxDb.Carp.WagV4.0, filter = list(gene_id = "ENSCCRG00000081265"))
##x_main <- tx_all[which.max(width(tx_all))]  # longest transcript only
#genMod <- GeneRegionTrack(
#  TxDb.Carp.WagV4.0,
#  chromosome = "CAJNDQ010000044.1",
#  start = start(sox2),
#  end = end(sox2),
#  strand = "+",
#  gene_id = "ENSCCRG00000081265",
#  name = ""
  #showId = TRUE,                   # display "SOX2" label
  #geneSymbol = TRUE,
  #transcriptAnnotation = "symbol", # label with gene symbol
  #col = NA,                        # no border
  #fill = "goldenrod3",             # light orange exons
  #col.line = "gray40",             # thin intron connectors
  #lwd = 0.5,                       # thin lines
  #fontcolor.feature = "gray20",    # text color
  #collapseTranscripts = TRUE,      # merge multiple isoforms
  #cex = 0.8,                       # slightly smaller font
  #collapseTranscripts = TRUE                        
#)


#genMod <- GeneRegionTrack(TxDb.Carp.WagV4.0, 
#                          start = start(sox2), end = end(sox2), 
#                          chr = "CAJNDQ010000044.1", strand = "+",
#                          gene_id = "ENSCCRG00000081265", name = "SOX2")


# Create Track for PADREs
#padresOverSox <- lapply(names(padres_by_stage), function(stage) {
#      
#      padresOverSox_stage <- subsetByOverlaps(padres_by_stage[[stage]], sox2)
#      return(padresOverSox_stage)
#})
#
#names(padresOverSox) <- names(padres_by_stage)
#
#padresAnnoList <- lapply(names(padresOverSox), function(stage) {
#      
#      padresAnnoStage <- AnnotationTrack(padresOverSox[[stage]], name = stage)
#      feature(padresAnnoStage) <- padresOverSox[[stage]]$name
#      return(padresAnnoStage)
#})
#
#names(padresAnnoList) <-  paste0("PADREs_", names(padres_by_stage), "_Track")
#
#list2env(padresAnnoList, envir = .GlobalEnv) # Extract Tracks in the list
## "PADREs_LB_Track" "PADREs_ES_Track" "PADREs_LS_Track" "PADREs_MS_Track" "PADREs_PH_Track" "PADREs_GA_Track"
#
## Create Tracks for ChromHMMM segments
#ChromHmmOverSox <- lapply(names(chromHMM_segs), function(stage) {
#      
#      ChromHmmOverSox_stage <- subsetByOverlaps(chromHMM_segs[[stage]], sox2)
#      return(ChromHmmOverSox_stage)
#})
#
#names(ChromHmmOverSox) <- names(chromHMM_segs)
#
#ChromHmmAnnoList <- lapply(names(ChromHmmOverSox), function(stage) {
#      
#      ChromHmmAnnoStage <- AnnotationTrack(ChromHmmOverSox[[stage]], name = stage)
#      feature(ChromHmmAnnoStage) <- ChromHmmOverSox[[stage]]$name
#      return(ChromHmmAnnoStage)
#})
#
#names(ChromHmmAnnoList) <- paste0("ChromHMM_", names(chromHMM_segs), "_Track")
#
#list2env(ChromHmmAnnoList, envir = .GlobalEnv) # Extract Tracks in the list
# "ChromHMM_LB_Track" "ChromHMM_ES_Track" "ChromHMM_LS_Track" "ChromHMM_MS_Track" "ChromHMM_PH_Track" "ChromHMM_GA_Track"

#sizes <- c(0.1, 0.2, rep(0.5, 12))
#
#pdf(file.path(plot_path, "browserScreenshot.pdf"), height = 8, width = 6)
#browser_screenshot <- plotTracks(list(gTrack, genMod, 
#                                      ChromHMM_LB_Track, ChromHMM_GA_Track, ChromHMM_ES_Track,
#                                      ChromHMM_MS_Track, ChromHMM_LS_Track, ChromHMM_PH_Track,
#                                      PADREs_LB_Track, PADREs_GA_Track, PADREs_ES_Track,
#                                      PADREs_MS_Track, PADREs_LS_Track, PADREs_PH_Track),
#                                  #scale = 0.25,
#                                  #sizes = c(.08, .08,.3, .3, .3, .3, .3, .3,.5, .5, .5, .5, .5, .5), #-> Try other cause this doesn't work
#                                  extend.left = 0.5,
#                                  EnhA      = "#E31A1C",  
#                                  OpenChr   = "#FF7F00",  
#                                  TssA1     = "#A6CEE3",  
#                                  TssA2     = "#33A02C",  
#                                  TssFlank1 = "#1F78B4",  
#                                  TssFlank2 = "#B2DF8A",  
#                                  Bival     = "#6A3D9A",  
#                                  PrC       = "#CAB2D6",  
#                                  Quies     = "#A1A2A3",  
#                                  EnhFlank  = "#FB9A99",
#                                  sizes = sizes,
#                                  from = 17420033, to = 17460243,
#                                  just.feature = "above",
#                                  background.title = "white",
#                                  col.title = "black",
#                                  fontcolor.title = "black",
#                                  cex.title = 0.7,
#                                  col.axis = "black",
#                                  col.border.title = NA,
#                                  col.frame = NA,
#                                  add53 = TRUE, add35 = TRUE,
#                                  col.line = NA,
#                                  showTitle = TRUE,
#                                  rotation.title = 0,
#                                  stacking = "squish")
#dev.off()

# Maybe I shouldn't select just the + strand at the begining
# Can I change the color of the "boxes" of PADREs?
# Show transcripts names
# Fix sizes

#browser_screenshot <- grid.grabExpr(plotTracks(
#  list(gTrack, genMod,  atacTrack, k4triTrack, k27acTrack, k4monoTrack,
#       k27triTrack, chromHMMTrack, fooAnnoTrack), scale = 0.25, 
#  sizes = c(.05, .05, .08, .08, .08, .08, .08, .3, .15),
#  `1_TssA1` = "#A6CEE3", `2_TssA2` = "#1F78B4", 
#  `3_TssFlank1` = "#33A02C", `4_TssFlank2` = "#B2DF8A",
#  `5_EnhA1` = "#E31A1C", `6_EnhFlank` = "#FB9A99", `6_EnhA2` = "#FB9A99",
#  `7_EnhWk1` = "#FF7F00", `8_Pois` = "#6A3D9A", `8_TssBiv` = "#6A3D9A",
#  `9_ReprPC` =  "#CAB2D6", `10_Quies` = "#A1A2A3", fontcolor.title = 1, 
#  col.axis = 1, background.title = "white",
#  transcriptAnnotation = "symbol", fontcolor.feature = 1, just.feature = "above"))
#
#
#browser_screenshot <- grid.grabExpr(plotTracks(
#  list(gTrack, genMod,  atacTrack, k4triTrack, k27acTrack, k4monoTrack,
#       k27triTrack, chromHMMTrack, fooAnnoTrack), scale = 0.25, 
#  sizes = c(.05, .05, .08, .08, .08, .08, .08, .3, .15),
#  `1_TssA1` = "#A6CEE3", `2_TssA2` = "#1F78B4", 
#  `3_TssFlank1` = "#33A02C", `4_TssFlank2` = "#B2DF8A",
#  `5_EnhA1` = "#E31A1C", `6_EnhFlank` = "#FB9A99", `6_EnhA2` = "#FB9A99",
#  `7_EnhWk1` = "#FF7F00", `8_Pois` = "#6A3D9A", `8_TssBiv` = "#6A3D9A",
#  `9_ReprPC` =  "#CAB2D6", `10_Quies` = "#A1A2A3", fontcolor.title = 1, 
#  col.axis = 1, background.title = "white",
#  transcriptAnnotation = "symbol", fontcolor.feature = 1, just.feature = "above"))
#  #cex.feature = .5, just.feature = "above", fontzise = 8))


#subChromHMM <-  subsetByOverlaps(genomeSegments$Prim5, 
#                                             irx3aLocus)
#start(subChromHMM[1]) <- start(irx3aLocus)
#end(subChromHMM[length(subChromHMM)]) <- end(irx3aLocus)
#
#chromHMMTrack <- AnnotationTrack(subChromHMM, 
#                            name = "ChromHMM")
#feature(chromHMMTrack) <- subChromHMM$name



# Supplementary figure
# Prepare tracks
ATAC_root <- "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/Carp_ATAC_R1_bigwig"
ChIP_root <- "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/Carp_ChIP_R1_bigwig"

ATACFiles <- c(
  "Late_blastula_R1.mLb.clN.bigWig",
  "Gastrula_R1.mLb.clN.bigWig",
  "Early_segmentation_R1.mLb.clN.bigWig",
  "Mid_segmentation_R1.mLb.clN.bigWig",
  "Late_segmentation_R1.mLb.clN.bigWig",
  "Prehatching_R1.mLb.clN.bigWig")

H3K4me3Files <- c(
  "Dome_K4me3_Rep1.bigWig",
  "Shield_K4me3_Rep1.bigWig",
  "EarlySomites_K4me3_Rep1.bigWig",
  "MidSomites_K4me3_Rep1.bigWig",
  "LateSomites_K4me3_Rep1.bigWig",
  "Prehatch_K4me3_Rep1.bigWig"
)

H3K27acFiles <- c(
  "Dome_K27ac_Rep1.bigWig",
  "Shield_K27ac_Rep1.bigWig",
  "EarlySomites_K27ac_Rep1.bigWig",
  "MidSomites_K27ac_Rep1.bigWig",
  "LateSomites_K27ac_Rep1.bigWig",
  "Prehatch_K27ac_Rep1.bigWig"
)

H3K27me3Files <- c(
  "Dome_K27me3_Rep1.bigWig",
  "Shield_K27me3_Rep1.bigWig",
  "EarlySomites_K27me3_Rep1.bigWig",
  "MidSomites_K27me3_Rep1.bigWig",
  "LateSomites_K27me3_Rep1.bigWig",
  "Prehatch_K27me3_Rep1.bigWig"
)


# ---- Function to create BED-based AnnotationTracks for ATAC and CHIP ----
makeATACBedTrack <- function(path, bed) {
  dat <- import(file.path(path, bed), which = GRanges(chr, IRanges(start, end)))
  strand(dat) <- "*"
  print(max(dat$score))
  
  DataTrack(
    range = dat,
    name = ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Late_blastula"), "LB",
              ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Gastrula"), "GA",
                ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Early_segmentation"), "ES",
                  ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Mid_segmentation"), "MS",
                    ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Late_segmentation"), "LS",
                      ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Prehatching"), "PH", NA)))))), 
    background.title = "brown", fontcolor = "black", fill = "navy", col.histogram = "navy", type = "hist",
  lwd = 0.5,              # thinner outline
  cex = 0.6,              # smaller symbols
  ylim = c(0, 10),       # based on max score
  yTicksAt = c(0, 5, 10),
  yTickLabel = c("0", " ", "0.6")
  )
}

makeCHIPBedTrack <- function(path, bed, color, ylim) {
  dat <- import(file.path(path, bed), which = GRanges(chr, IRanges(start, end)))
  strand(dat) <- "*"
  print(max(dat$score))
  DataTrack(
    range = dat,
    name = ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Dome"), "LB",
              ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Shield"), "GA",
                ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "EarlySomites"), "ES",
                  ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "MidSomites"), "MS",
                    ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "LateSomites"), "LS",
                      ifelse(str_detect(tools::file_path_sans_ext(basename(bed)), "Prehatch"), "PH", NA)))))), 
    background.title = "brown", fontcolor = "black", fill = color, col.histogram = color, type = "hist",
  lwd = 0.5,              # thinner outline
  cex = 0.6,              # smaller symbols
  ylim = c(0, ylim),       # reduce peak height
  yTicksAt = c(0, ylim/2, ylim),
  yTickLabel = c("0", " ", ylim)
  )
}


# Create bed tracks
ATACbedTracks <- lapply(ATACFiles, function(bed) {
  makeATACBedTrack(ATAC_root, bed)
})

H3K4me3bedTracks <- lapply(H3K4me3Files, function(bed) {
  makeCHIPBedTrack(ChIP_root, bed, "tomato", 4)
})

H3K27acbedTracks <- lapply(H3K27acFiles, function(bed) {
  makeCHIPBedTrack(ChIP_root, bed, "darkgreen", 3)
})

H3K27me3bedTracks <- lapply(H3K27me3Files, function(bed) {
  makeCHIPBedTrack(ChIP_root, bed, "purple", 10)
})

ATAC_label <- DataTrack(
  data = numeric(0),
  name = "ATAC",
  ylim = c(0,1),
  col.axis = NA,
  col.title = "black",
  background.title = "white"
)

H3K4me3_label <- DataTrack(
  data = numeric(0),
  name = "H3K4me3",
  ylim = c(0,1),
  col.axis = NA,
  col.title = "black",
  background.title = "white"
)

H3K27ac_label <- DataTrack(
  data = numeric(0),
  name = "H3K27ac",
  ylim = c(0,1),
  col.axis = NA,
  col.title = "black",
  background.title = "white"
)

H3K27me3_label <- DataTrack(
  data = numeric(0),
  name = "H3K27me3",
  ylim = c(0,1),
  col.axis = NA,
  col.title = "black",
  background.title = "white"
)

# ---- Final track list ----
all_tracks_sup <- c(
  list(axisTrack, genMod,
       chromHMM_label),     # section header
  chromHMMbedTracks,
  list(PADREs_label),       # section header
  padresbedTracks,
  list(ATAC_label),
  ATACbedTracks,
  list(H3K4me3_label),
  H3K4me3bedTracks,
  list(H3K27ac_label),
  H3K27acbedTracks,
  list(H3K27me3_label),
  H3K27me3bedTracks
)

pdf(file.path(plot_path, "browserScreenshotSupl_v1.pdf"), height = 9.973, width = 4.858)
plotTracks(
  all_tracks_sup,
  from = start, to = end,
  chromosome = chr,
  sizes = c(0.1, 0.1, 0.05, rep(0.05, length(chromHMMbedTracks)),
            0.05, rep(0.05, length(padresbedTracks)), 
            0.05, rep(0.05, length(ATACbedTracks)), 
            0.05, rep(0.05, length(H3K4me3bedTracks)),
            0.05, rep(0.05, length(H3K27acbedTracks)),
            0.05, rep(0.05, length(H3K27me3bedTracks))),
  background.title = "white",
  col.title = "black",
  cex.title = 0.6,
  fontcolor.title = "black",
  cex.title = 0.5,
  cex.axis = 0.5,
  shape = "box",
  just.group = "above",
  col.axis = "black",
  col.line = NA, 
  cex.feature = .5, just.feature = "above"
)
dev.off()

