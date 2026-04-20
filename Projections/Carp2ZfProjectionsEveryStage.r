#######################################################################################
#                             Projections  Carp Zebrafish LS                          #
#######################################################################################
# Version: 1
# Created: 28-Nov-2025
# Context: Repeat projections just for the peaks present in each stage in carp in zf (on the general version I use consensus peaks for zebrafish)


library(tidyverse)
library(plyranges)
library(rtracklayer)
library(CNEr)
library(kohonen)
library(aweSOM)
library(ChIPseeker)
library(GenomicFeatures)
library(genomation)
library(RColorBrewer)

# Out data path
out_path <- "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/projectionsEveryStage/out_data"

# Plots path
plot_path <- "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/projectionsEveryStage/plots"

# Chromosomes equivalence
sub_genomes <- readxl::read_xlsx("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/projectionsEveryStage/in_data/CarpChromosomeSubgenomes.xlsx")

# Carp PADREs
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/projectionsEveryStage/in_data/padres.RData")

# Zebrafish PADREs
track_files <- list(Dome_10 = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/dome_cPADREs.bed",
                    Esomites_10 = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/Hpf12_cPADREs.bed",
                    Lsomites_10 = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/prim5_cPADREs.bed",
                    PreHatch_10 = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/longPec_cPADREs.bed",
                    Shield_10 = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/Epi75_cPADREs.bed") # We don't have mid somites
allZf_cPADREs <- lapply(track_files, import)

# Chain to project carp to zf
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/projectionsEveryStage/in_data/zf_chain.RData")


# Common peaks between carp subgenome A and B 
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/projectionsEveryStage/in_data/common_peaks_id.RData")

# Load carp projections between subgenomes
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/projectionsEveryStage/in_data/aPeaksToB.RData")
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/projectionsEveryStage/in_data/bPeaksToA.RData")

# Take out gastrula from carp PADREs because I don't have it for zf
names(padres)
stages_noMS <- c("Dome_10", "Esomites_10", "Lsomites_10", "PreHatch_10", "Shield_10")

# Looping projections for each stage
ls_homology <- lapply(stages_noMS, function(stage) {
  print(stage)

  padres_stage <- padres[[stage]]

  # Select late somites
  a_peaks <- padres_stage[which(padres_stage$subgenome == "A")] 
  b_peaks <- padres_stage[which(padres_stage$subgenome == "B")] 

  # Filter out quiescent in each stage
  a_peaks <- a_peaks %>%
  as.data.frame() %>%
  filter(name != "Quies") %>%
  GRanges()

  b_peaks <- b_peaks %>%
    as.data.frame() %>%
    filter(name != "Quies") %>%
    GRanges()

  peaks <- c(a_peaks, b_peaks)

  # Turn the peaks data into unstranded to get a correct overlap
  strand(a_peaks) <- "*"
  strand(b_peaks) <- "*"
  strand(peaks) <- "*"

  # Total Ccarpio peaks projected to zf
  names(peaks) <- peaks$Geneid
  peaks_to_zf <- liftOver(peaks, zf_chain) # Ccarpio PADREs projected to zebrafish genome
  peaks_to_zf <- reduce(peaks_to_zf, min.gap = 300)
  peaks_to_zf <- unlist(peaks_to_zf[elementNROWS(peaks_to_zf) == 1]) # to flatten a GRangesList into a simple GRanges, but only keeping the elements that successfully mapped to exactly one region
  # To ensure you work only with high-confidence, uniquely mapped peaks after lifting over from one genome assembly to another.

  # SubgA peaks to zf
  a_to_zf <- liftOver(a_peaks, zf_chain) # SubgA PADREs projected to zebrafish genome
  names(a_to_zf) <- a_peaks$Geneid
  a_to_zf <- reduce(a_to_zf, min.gap = 300)
  a_to_zf <- unlist(a_to_zf[elementNROWS(a_to_zf) == 1]) # 57892 PADREs from SubgA can be projected to zf genome before correction

  # Checking if peaks have been correctly mapped to the corresponding chromosome in zf
  zf2a_chr <- setNames(sub_genomes$A_ensembl_id, sub_genomes$danio_chr) # Map ZF -> A chromosome
  a_chr <- zf2a_chr[as.character(seqnames(a_to_zf))] # Get matching A chromosome for each peak
  a_chr_geneids <- split(mcols(a_peaks)$Geneid, as.character(seqnames(a_peaks))) # Create lookup: A chromosome -> Geneid list
  peak_names <- names(a_to_zf) # Match each peak to its corresponding A-Geneid list

  a_to_zf$chr_check <- mapply(function(chr, gid) { # Fast vectorized check
    if (is.na(chr) || is.na(gid)) return(NA)
    gid %in% a_chr_geneids[[chr]]
  }, chr = a_chr, gid = peak_names)

  a_to_zf <- a_to_zf %>%
    mutate(chr_check = ifelse(is.na(chr_check), FALSE, chr_check))
  a_to_zf <- a_to_zf[a_to_zf$chr_check == TRUE,]

  # SubgB peaks to zf
  b_to_zf <- liftOver(b_peaks, zf_chain) # SubgB PADREs projected to zebrafish genome
  names(b_to_zf) <- b_peaks$Geneid
  b_to_zf <- reduce(b_to_zf, min.gap = 300)
  b_to_zf <- unlist(b_to_zf[elementNROWS(b_to_zf) == 1]) # 63702 PADREs from SubgB can be projected to zf genome before correction

  # Checking if peaks have been correctly mapped to the corresponding chromosome in zf
  zf2b_chr <- setNames(sub_genomes$B_ensembl_ID, sub_genomes$danio_chr) # Map ZF -> B chromosome
  b_chr <- zf2b_chr[as.character(seqnames(b_to_zf))] # Get matching B chromosome for each peak
  b_chr_geneids <- split(mcols(b_peaks)$Geneid, as.character(seqnames(b_peaks))) # Create lookup: B chromosome -> Geneid list
  peak_names <- names(b_to_zf) # Match each peak to its corresponding A-Geneid list

  b_to_zf$chr_check <- mapply(function(chr, gid) { # Fast vectorized check
    if (is.na(chr) || is.na(gid)) return(NA)
    gid %in% b_chr_geneids[[chr]]
  }, chr = b_chr, gid = peak_names)

  b_to_zf <- b_to_zf %>%
      mutate(chr_check = ifelse(is.na(chr_check), FALSE, chr_check))
  b_to_zf <- b_to_zf[b_to_zf$chr_check == TRUE,] # Filter the peaks correctly mapped

  # Export for IGV
  export(a_to_zf, file.path(out_path, paste0("aPeaksToZf_", stage, ".bed")))
  export(b_to_zf, file.path(out_path, paste0("bPeaksToZf_", stage, ".bed")))
  saveRDS(a_to_zf,file.path(out_path, paste0("aPeaksToZf_", stage, ".rds")))
  saveRDS(b_to_zf,file.path(out_path, paste0("bPeaksToZf_", stage, ".rds")))

  # Select Zf PADREs from this stage
  zf_cPADREs <- allZf_cPADREs[[stage]]

  # Exclude quiescent
  zf_cPADREs <- zf_cPADREs %>%
    as.data.frame() %>%
    filter(name != "10_Quies") %>%
    GRanges()

  # Fix seq levels
  seqlevels(zf_cPADREs) <- gsub( ".*_", "", seqlevels(zf_cPADREs))
  seqlevels(zf_cPADREs) <- gsub( "chr", "", seqlevels(zf_cPADREs))
  seqlevels(zf_cPADREs) <- gsub( "v", ".", seqlevels(zf_cPADREs)) 

  # Overlap carp peaks to zf peaks
  a_overlaps <- subsetByOverlaps(a_to_zf, zf_cPADREs)
  b_overlaps <- subsetByOverlaps(b_to_zf, zf_cPADREs)

  # Common overlaps between A, B and ZF
    # In order to be a common overlap A and B peaks need to overlap with ZF and to be in common peaks list
    # Filter the common peaks that are not quiescent in any of the subgenomes
  common_peaks_id_LS <- subset(common_peaks_id, common_peaks_id$a_peak_id %in% a_peaks$Geneid & common_peaks_id$b_peak_id %in% b_peaks$Geneid)

  a_common <- subsetByOverlaps(a_overlaps, b_overlaps)
  a_common <- a_common %>%
      mutate(reciprocal = ifelse(names(a_common) %in% common_peaks_id_LS$a_peak_id, TRUE, FALSE))
  # Because it is possible that the projections of both subgenomes to zf overlap, but the peaks don't overlap between them 
  a_common <- a_common %>% filter(reciprocal == TRUE)


  b_common <- subsetByOverlaps(b_overlaps, a_overlaps)
  b_common <- b_common %>%
      mutate(reciprocal = ifelse(names(b_common) %in% common_peaks_id_LS$b_peak_id, TRUE, FALSE))
  b_common <- b_common %>% filter(reciprocal == TRUE)  

  # Export common peaks for heatmaps
  export(a_common,  file.path(out_path, paste0("a_common_", stage, ".bed"))) # A peaks to zf that are also in b
  export(b_common,  file.path(out_path, paste0("b_common_", stage, ".bed"))) # B peaks to zf that are also in a
  saveRDS(a_common, file.path(out_path, paste0("a_common_", stage, ".rds")))
  saveRDS(b_common, file.path(out_path, paste0("b_common_", stage, ".rds")))

  # Let's explore the rest of projections that doesn't have triple overlap
  otherProj_a <- a_to_zf[!(names(a_to_zf) %in% names(a_common)),] 
  otherProj_b <- b_to_zf[!(names(b_to_zf) %in% names(b_common)),] 

  a_overlap_zf <- subsetByOverlaps(otherProj_a, zf_cPADREs) 
  a_nonOverlap_zf <- otherProj_a[!(names(otherProj_a) %in% names(a_overlap_zf)),] 

  b_overlap_zf <- subsetByOverlaps(otherProj_b, zf_cPADREs)
  b_nonOverlap_zf <- otherProj_b[!(names(otherProj_b) %in% names(b_overlap_zf)),] 

  a_overlap_zf_projB <- a_overlap_zf[names(a_overlap_zf) %in% aPeaksToB$name, ] 
  a_overlap_zf_NotProjB <- a_overlap_zf[!(names(a_overlap_zf) %in% aPeaksToB$name), ] 

  b_overlap_zf_projA <- b_overlap_zf[names(b_overlap_zf) %in% bPeaksToA$name, ] 
  b_overlap_zf_NotProjA <- b_overlap_zf[!(names(b_overlap_zf) %in% bPeaksToA$name), ] 

  # Let's explore the non projected
  a_nonProjZf <- a_peaks[!(a_peaks$Geneid %in% names(a_to_zf)),] 
  a_nonProjZf_projB <- a_nonProjZf[a_nonProjZf$Geneid %in% aPeaksToB$name, ] 
  a_nonProjZf_NotProjB <- a_nonProjZf[!(a_nonProjZf$Geneid %in% aPeaksToB$name), ] 

  b_nonProjZf <- b_peaks[!(b_peaks$Geneid %in% names(b_to_zf)),] 
  b_nonProjZf_projA <- b_nonProjZf[b_nonProjZf$Geneid %in% bPeaksToA$name, ] 
  b_nonProjZf_NotProjA <- b_nonProjZf[!(b_nonProjZf$Geneid %in% bPeaksToA$name),] 

  # Create homology variables
  a_homology <- a_peaks %>%
    dplyr::select(Geneid, Length) %>%
    mutate(subgenome = "A",
           zf_homology = ifelse(Geneid %in% a_nonProjZf_NotProjB$Geneid, "NotProjZf_NotProjB",
                            ifelse(Geneid %in% a_nonProjZf_projB$Geneid, "NotProjZf_ProjB",
                              ifelse(Geneid %in% names(a_overlap_zf_NotProjB), "OverlapZf_NotProjB",
                                ifelse(Geneid %in% names(a_overlap_zf_projB), "OverlapZf_ProjB",
                                  ifelse(Geneid %in% names(a_common), "OverlapZf_OverlapB",
                                    ifelse(Geneid %in% names(a_nonOverlap_zf), "ProjZf_NotOverlapZf", NA)))))),
             zf_homo_simplified = ifelse(zf_homology == "OverlapZf_OverlapB", "OverlapCarpZf",
                                    ifelse(zf_homology == "OverlapZf_ProjB" |  zf_homology == "OverlapZf_NotProjB", "OverlapZf",
                                      ifelse(zf_homology == "ProjZf_NotOverlapZf", "ProjectedZf",
                                        ifelse(zf_homology == "NotProjZf_NotProjB" | zf_homology == "NotProjZf_ProjB", "NotProjectedZf", NA)))))

  b_homology <- b_peaks %>%
    dplyr::select(Geneid, Length) %>%
    mutate(subgenome = "B",
           zf_homology = ifelse(Geneid %in% b_nonProjZf_NotProjA$Geneid, "NotProjZf_NotProjA",
                            ifelse(Geneid %in% b_nonProjZf_projA$Geneid, "NotProjZf_ProjA",
                              ifelse(Geneid %in% names(b_overlap_zf_NotProjA), "OverlapZf_NotProjA",
                                ifelse(Geneid %in% names(b_overlap_zf_projA), "OverlapZf_ProjA",
                                  ifelse(Geneid %in% names(b_common), "OverlapZf_OverlapA",
                                    ifelse(Geneid %in% names(b_nonOverlap_zf), "ProjZf_NotOverlapZf", NA)))))),
             zf_homo_simplified = ifelse(zf_homology == "OverlapZf_OverlapA", "OverlapCarpZf",
                                    ifelse(zf_homology == "OverlapZf_ProjA" |  zf_homology == "OverlapZf_NotProjA", "OverlapZf",
                                      ifelse(zf_homology == "ProjZf_NotOverlapZf", "ProjectedZf",
                                        ifelse(zf_homology == "NotProjZf_NotProjA" | zf_homology == "NotProjZf_ProjA", "NotProjectedZf", NA))))) 

  peaks_homology <- c(a_homology, b_homology)

  # Save dataset with homology data
  saveRDS(peaks_homology, file = file.path(out_path, paste0("peaks_homology_", stage, ".rds")))

  # return object to save a list
  return(peaks_homology) 

   })

names(ls_homology) <- stages_noMS
class(ls_homology)


# Barplot for each stage

paper_colors <- c("#FF7F00", "#33A02C", "#6A3D9A", "#1F78B4")

lapply(stages_noMS, function(stage) {
  print(stage)

  # Filter stage
  peaks_homology <- ls_homology[[stage]]


  # Prepare data for plotting
  nA <- peaks_homology %>%
    as.data.frame() %>%
    filter(subgenome == "A") %>%
    nrow()

  nB <- peaks_homology %>%
    as.data.frame() %>%
    filter(subgenome == "B") %>%
    nrow()


  homo_barplot <- peaks_homology %>%
    as.data.frame() %>%
    mutate(N_subgenome = ifelse(subgenome == "A", nA,
                            ifelse(subgenome == "B", nB, NA))) %>%
    group_by(subgenome, N_subgenome, zf_homo_simplified) %>%
    summarise(N = n()) %>%
    ungroup() %>%
    mutate(Freq = round(N/N_subgenome*100, 1),
           Freq = paste0(Freq, "%")) %>%
    ggplot(aes(x = subgenome, y = N, fill = zf_homo_simplified)) +
      geom_bar(position = "stack", stat = "identity", alpha = 0.8) +
      theme_bw() +
      labs(x = " ", y = "Number of Peaks", fill = "Homology group", title = "Projections Carp to Zebrafish") +
      geom_text(aes(label = Freq), position = position_stack(vjust = 0.5), size = 6) +
      scale_y_continuous(labels = ~ format(.x, scientific = FALSE)) + 
      scale_fill_manual(values = paper_colors)

  # Export plot
  pdf(file.path(plot_path, paste0("barplot_proj_", stage, ".pdf")), height = 6, width = 6)
  print(homo_barplot)
  dev.off()

   })


 

#### Heatmap ####
# Import peaks data
aPeaksToZf_list <- list(Dome_10 = file.path(out_path, "aPeaksToZf_Dome_10.bed"),
                        Esomites_10 = file.path(out_path, "aPeaksToZf_Esomites_10.bed"),
                        Lsomites_10 = file.path(out_path, "aPeaksToZf_Lsomites_10.bed"),
                        #Msomites_10 = file.path(out_path, "aPeaksToZf_Msomites_10.bed"),
                        PreHatch_10 = file.path(out_path, "aPeaksToZf_PreHatch_10.bed"),
                        Shield_10 = file.path(out_path, "aPeaksToZf_Shield_10.bed"))

aToZf <- lapply(aPeaksToZf_list, import)

bPeaksToZf_list <- list(Dome_10 = file.path(out_path, "bPeaksToZf_Dome_10.bed"),
                        Esomites_10 = file.path(out_path, "bPeaksToZf_Esomites_10.bed"),
                        Lsomites_10 = file.path(out_path, "bPeaksToZf_Lsomites_10.bed"),
                        #Msomites_10 = file.path(out_path, "bPeaksToZf_Msomites_10.bed"),
                        PreHatch_10 = file.path(out_path, "bPeaksToZf_PreHatch_10.bed"),
                        Shield_10 = file.path(out_path, "bPeaksToZf_Shield_10.bed"))

bToZf <- lapply(bPeaksToZf_list, import)


# Import ATAC signals for ZF -- > targets
track_files_zf <- list(Dome_10 = "https://danio-code-dcc.genereg.net/files/annotated_files/ATAC-seq/DCD007265BS/ATAC-seq_Skarmeta_Lab_0002AS.DCD003082SQ.danRer11.USERmickael.dong.R1.merged.filt.tn5.rpm.signal.bigwig",
                       Esomites_10 = "https://danio-code-dcc.genereg.net/files/annotated_files/ATAC-seq/DCD007268BS/ATAC-seq_Skarmeta_Lab_0002AS.DCD003096SQ.danRer11.USERmickael.dong.R1.merged.filt.tn5.rpm.signal.bigwig",
                       Lsomites_10 = "https://danio-code-dcc.genereg.net/files/annotated_files/ATAC-seq/DCD000152BS/ATAC-seq_Skarmeta_Lab_0001AS.DCD000395SQ.danRer11.USERpanosfirbas.R1.merged.filt.tn5.rpm.signal.bigwig",
                       PreHatch_10 = "https://danio-code-dcc.genereg.net/files/annotated_files/ATAC-seq/DCD007269BS/ATAC-seq_Skarmeta_Lab_0002AS.DCD003088SQ.danRer11.USERmickael.dong.R1.merged.filt.tn5.rpm.signal.bigwig",
                       Shield_10 = "https://danio-code-dcc.genereg.net/files/annotated_files/ATAC-seq/DCD007267BS/ATAC-seq_Skarmeta_Lab_0002AS.DCD003089SQ.danRer11.USERmickael.dong.R1.merged.filt.tn5.rpm.signal.bigwig")

tracks_zf <- lapply(track_files_zf, import)
names(tracks_zf)

#Fixing seqnames in zf
tracks_zf <- lapply(tracks_zf, function(i) {
    seqlevels(i) <- gsub( ".*_", "", seqlevels(i))
    seqlevels(i) <- gsub( "chr", "", seqlevels(i))
    seqlevels(i) <- gsub( "v", ".", seqlevels(i)) 
    return(i)
    })


# Import ATAC signals for carp
ATAC_root <- "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/Carp_ATAC_R1_bigwig/"
ATAC_suffix <- "_R1.mLb.clN.bigWig"

track_files_carp <- list(Dome_10 = paste0(ATAC_root, "Late_blastula", ATAC_suffix),
                         Esomites_10 = paste0(ATAC_root, "Early_segmentation", ATAC_suffix),
                         Lsomites_10 = paste0(ATAC_root, "Late_segmentation", ATAC_suffix),
                         #Msomites_10 = paste0(ATAC_root, "Mid_segmentation", ATAC_suffix),
                         PreHatch_10 = paste0(ATAC_root, "Prehatching", ATAC_suffix),
                         Shield_10 = paste0(ATAC_root, "Gastrula", ATAC_suffix))
tracks_carp <- lapply(track_files_carp, import)

paper_colors <- c("#6A3D9A", "#33A02C", "#1F78B4")



lapply(names(tracks_carp), function(stage) {

  print(stage)

  # Filter stage
  peaks_homology <- ls_homology[[stage]]
  padres_stage <- padres[[stage]]
  aToZf_stage <- aToZf[[stage]]
  bToZf_stage <- bToZf[[stage]]
  tracks_carp_stage <- tracks_carp[[stage]]
  tracks_zf_stage <- tracks_zf[[stage]]

  # Filter projected peaks
homology_groups <- peaks_homology %>%
  as.data.frame() %>%
  dplyr::filter(zf_homo_simplified != "NotProjectedZf") %>%
  dplyr::select(Geneid, zf_homo_simplified) %>%
  dplyr::rename(homo_group = zf_homo_simplified)

# Create peaks matrix
peak_mat <- padres_stage %>% 
    as.data.frame() %>%
    dplyr::filter(name != "Quies") %>%
    inner_join(homology_groups, by = "Geneid") %>%
    mutate(homo_group = factor(homo_group, levels = c("OverlapCarpZf", "OverlapZf", "ProjectedZf"))) %>%
    GRanges()

# Create projections matrix
proj_mat <- c(aToZf_stage, bToZf_stage) 

proj_mat <- proj_mat %>%
  as.data.frame() %>%
  dplyr::rename(Geneid = name) %>%
  inner_join(homology_groups, by = "Geneid") %>%
  filter(Geneid %in% peak_mat$Geneid) %>%
  mutate(homo_group = factor(homo_group, levels = c("OverlapCarpZf", "OverlapZf", "ProjectedZf"))) %>%
    GRanges()


# Ensure all GRanges have the same order
idx <- peak_mat$Geneid
names(peak_mat) <- peak_mat$Geneid
names(proj_mat) <- proj_mat$Geneid
proj_mat <- proj_mat[idx]

# Create list of matrices for GRanges
l_peaks <- list(peaks = peak_mat,
                projections = proj_mat)


# Create list of matrices for ATAC signals
l_tracks <- list(peaks = tracks_carp_stage,
                 projections = tracks_zf_stage)

# Score matrices 
matrices_by_subgenome <- lapply(names(l_peaks), function(name) {
    ScoreMatrixBin(
      windows = as(resize(l_peaks[[name]], 4000, fix = "center"), #Resizes each region in windows to be 4,000 bp wide, keeping the original center fixed.
                                              # This means each region is now ±2000 bp from its midpoint 
                                      Class = "GRanges"), 
      target = l_tracks[[name]],
      weight.col = "score",
      bin.num = 400, # 4000/400 = 10 --> Each window will be divided into 400 equal-width bins of 10 bp
      strand.aware = TRUE
    )
  })

print("Score Matrix created")

# Transform to ScoreMatrixList
matrices <- ScoreMatrixList(matrices_by_subgenome)

# Intersect score matrices
m.intersect <- intersectScoreMatrixList(matrices)
names(m.intersect) <- c("Carp peaks", "Projections to Zebrafish")

scoreMat_segs <- l_peaks$projections$homo_group[
  as.integer(rownames(m.intersect[[2]]))
  ]

pdf(file.path(plot_path, paste0("heatmap_", stage, ".pdf")), height = 3, width = 4) 
  multiHeatMatrix(m.intersect, col = brewer.pal(9, "Blues"),
                  xcoords = c(-2000, 2000), group = factor(scoreMat_segs),
                  order = TRUE, group.col = paper_colors,
                  cex.lab = .5, cex.axis = .5, cex.legend = .5,
                  winsorize = c(0, 99), common.scale = TRUE)
  
dev.off()

print("Heatmap saved")


# Score plot
position_values <- seq(-2000, 2000, length.out = ncol(m.intersect[[1]])) # Positions
groups <- levels(scoreMat_segs) # Group names
n_matrices <- length(m.intersect)

#httpgd::hgd()
pdf(file.path(plot_path, paste0("scorePlot_", stage, ".pdf")), height = 2.750, width = 6.463)  # wider if multiple plots

# Set up plotting grid: 1 row, n_matrices columns
par(mfrow = c(1, n_matrices), mar = c(4, 4, 2, 1))  # adjust margins if needed

colors <- paper_colors[c(2, 1, 3)]

# Loop over matrices and plot separately
for (i in seq_along(m.intersect)) {
  mat <- m.intersect[[i]]
  
  # Create empty plot for this matrix
  plot(NULL,
       xlim = range(position_values),
       ylim = c(0, 1),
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

print("Score plot saved")

   })


