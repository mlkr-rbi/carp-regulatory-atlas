#######################################################################################
#                             Projections  Carp Zebrafish                             #
#######################################################################################
# Version: 2
# Created: 06-Nov-2025
# Context: projections from different subgenomes and to the zebrafish genome using permissive set
# Update: repeat the analysis after correctin carp overlaps

library(tidyverse)
library(plyranges)
library(rtracklayer)
library(CNEr)
library(kohonen)
library(aweSOM)
library(ChIPseeker)
library(GenomicFeatures)
library(CAGEr)

# Subgenomes
sub_genomes <- readxl::read_xlsx("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/CarpChromosomeSubgenomes.xlsx")

# sub_genomes object contains a row for each of the 25 chromosomes in D.rerio
# then it has a column indicating the chr number in subgenome A and another one for subgenome B in C.carpio
# and then two more columns with the id in ensmbl for each chr/scaffold. One column for subgenome A and one for B

# Upload ChromHMM data
chromHMM_files <- list.files("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/carpChromHMM/Feb25_analysis_with_selected_bam_files/", 
                             pattern = "_dense\\.bed", full.names = TRUE)

chromHMM_segs <- lapply(chromHMM_files, import)
names(chromHMM_segs) <- sapply(chromHMM_segs, function(x) x@trackLine@name)

#### Define PADREs

stage_names = c("EnhA", "OpenChr", "TssA1", "TssA2", "TssFlank2",
                "TssFlank1", "Bival", "PrC", "Quies", "EnhFlank")
names(stage_names) <- as.character(1:10)

atac_expression <- read_tsv("/home/apardo/Ccarpio/damir_paper/permissiveSet/data/consensus_peaks.mRp.clN.featureCounts.txt", comment = "#") # Peaks with open chromatin
colnames(atac_expression)
stage_expression <- atac_expression

enumerated_stages <- paste0(c("06_", "04_", "01_", "03_", "04_", "02_", 
                                    "05_","03_", "05_", "02_",  "06_","02_",
                                    "01_", "03_", "05_", "06_", "04_", "01_") ,
                                             str_remove(basename( #basename takes just the filename from a path
                                               colnames(stage_expression)[7:24]), ".mLb.clN.bam"))
enumerated_stages

colnames(stage_expression)[7:24] <- enumerated_stages
stage_expression <- relocate(stage_expression, 
                             c(colnames(stage_expression)[1:6], sort(enumerated_stages))) # change column order

nrow(stage_expression) # this is the number of PADREs found in C.carpio. Either genome A or B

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
  mutate(subgenome = determine_subgenome(Chr) ) #same nrow as stage_expression. Here we are just adding info about in which subgenome from ensmbl is found

sum(is.na(stage_expression_subgenome$subgenome)) # 752 peaks are not in any of the subgenome scaffolds from ensembl--> So not all scaffolds are registered in ensembl??
length(unique(stage_expression_subgenome$Chr)) # 228 unique scaffolds in the file
length(unique(stage_expression_subgenome[is.na(stage_expression_subgenome$subgenome), ]$Chr)) # 178 scaffolds are not in any of the subgenomes. 
# So we have 50 unique scaffolds = chromosomes in both subgenomes. 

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
peaks # 255028

# Turn the peaks data into unstranded to get a correct overlap
a_peaks_stranded <- a_peaks
b_peaks_stranded <- b_peaks
peaks_stranded <- peaks

strand(a_peaks) <- "*"
strand(b_peaks) <- "*"
strand(peaks) <- "*"

# Chain to project carp to zf
zf_chain <- import.chain("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/Carp.Zebrafish.stiched.liftOver")

# I will also save the information on the strand where they are projected even if I won't use it for now

# Total Ccarpio peaks to zf
names(peaks_stranded) <- peaks_stranded$Geneid
peaks_to_zf_stranded <- liftOver(peaks_stranded, zf_chain) # Ccarpio PADREs projected to zebrafish genome
peaks_to_zf_stranded <- reduce(peaks_to_zf_stranded, min.gap = 300)
elementNROWS(peaks_to_zf_stranded)
peaks_to_zf_stranded <- unlist(peaks_to_zf_stranded[elementNROWS(peaks_to_zf_stranded) == 1]) # to flatten a GRangesList into a simple GRanges, but only keeping the elements that successfully mapped to exactly one region
# To ensure you work only with high-confidence, uniquely mapped peaks after lifting over from one genome assembly to another.
length(peaks_to_zf_stranded) # 177879 PADREs from Ccarpio can be projected into zebrafish genome

# SubgA peaks to zf
a_to_zf_stranded <- liftOver(a_peaks_stranded, zf_chain) # SubgA PADREs projected to zebrafish genome
names(a_to_zf_stranded) <- a_peaks_stranded$Geneid
elementNROWS(a_to_zf_stranded)
a_to_zf_stranded <- reduce(a_to_zf_stranded, min.gap = 300)
elementNROWS(a_to_zf_stranded)
a_to_zf_stranded <- unlist(a_to_zf_stranded[elementNROWS(a_to_zf_stranded) == 1]) # 84718 PADREs from SubgA can be projected to zf genome before correction
length(a_to_zf_stranded)

# Checking if peaks have been correctly mapped to the corresponding chromosome in zf
zf2a_chr <- setNames(sub_genomes$A_ensembl_id, sub_genomes$danio_chr) # Map ZF -> A chromosome
a_chr <- zf2a_chr[as.character(seqnames(a_to_zf_stranded))] # Get matching A chromosome for each peak
a_chr_geneids <- split(mcols(a_peaks_stranded)$Geneid, as.character(seqnames(a_peaks_stranded))) # Create lookup: A chromosome -> Geneid list
peak_names <- names(a_to_zf_stranded) # Match each peak to its corresponding A-Geneid list

a_to_zf_stranded$chr_check <- mapply(function(chr, gid) { # Fast vectorized check
  if (is.na(chr) || is.na(gid)) return(NA)
  gid %in% a_chr_geneids[[chr]]
}, chr = a_chr, gid = peak_names)

table(a_to_zf_stranded$chr_check) # FALSE = 2691, TRUE = 81213, NA = 814 --> 814 A peaks mapped to scaffolds of zf that do not appear in the sub_genomes files
#sum(is.na(a_to_zf$chr_check))
#a_to_zf[which(is.na(a_to_zf$chr_check))]
#a_peaks[a_peaks$Geneid == "Peak_9018",]
#sub_genomes[sub_genomes$A_ensembl_id== "CAJNDQ010000003.1",] # danio_chr 16
a_to_zf_stranded <- a_to_zf_stranded %>%
    mutate(chr_check = ifelse(is.na(chr_check), FALSE, chr_check))
a_to_zf_stranded <- a_to_zf_stranded[a_to_zf_stranded$chr_check == TRUE,] # Filter the peaks correctly mapped
length(a_to_zf_stranded) # 81213 A peaks projected to zf

# SubgB peaks to zf
b_to_zf_stranded <- liftOver(b_peaks_stranded, zf_chain) # SubgB PADREs projected to zebrafish genome
names(b_to_zf_stranded) <- b_peaks_stranded$Geneid
elementNROWS(b_to_zf_stranded)
b_to_zf_stranded <- reduce(b_to_zf_stranded, min.gap = 300)
elementNROWS(b_to_zf_stranded)
b_to_zf_stranded <- unlist(b_to_zf_stranded[elementNROWS(b_to_zf_stranded) == 1]) # 93081 PADREs from SubgB can be projected to zf genome before correction
length(b_to_zf_stranded)
# 49178+54334 = 103512 --> So 103563-103512 51 Ccarpio peaks cannot be located in the ensembl scaffolds from subgenome A and B

# Checking if peaks have been correctly mapped to the corresponding chromosome in zf
zf2b_chr <- setNames(sub_genomes$B_ensembl_ID, sub_genomes$danio_chr) # Map ZF -> B chromosome
b_chr <- zf2b_chr[as.character(seqnames(b_to_zf_stranded))] # Get matching B chromosome for each peak
b_chr_geneids <- split(mcols(b_peaks_stranded)$Geneid, as.character(seqnames(b_peaks_stranded))) # Create lookup: B chromosome -> Geneid list
peak_names <- names(b_to_zf_stranded) # Match each peak to its corresponding A-Geneid list

b_to_zf_stranded$chr_check <- mapply(function(chr, gid) { # Fast vectorized check
  if (is.na(chr) || is.na(gid)) return(NA)
  gid %in% b_chr_geneids[[chr]]
}, chr = b_chr, gid = peak_names)

table(b_to_zf_stranded$chr_check) # FALSE = 3165, TRUE = 89031, NA = 885 --> 885 A peaks mapped to scaffolds of zf that do not appear in the sub_genomes files
sum(is.na(b_to_zf_stranded$chr_check))

b_to_zf_stranded <- b_to_zf_stranded %>%
    mutate(chr_check = ifelse(is.na(chr_check), FALSE, chr_check))
b_to_zf_stranded <- b_to_zf_stranded[b_to_zf_stranded$chr_check == TRUE,] # Filter the peaks correctly mapped
length(b_to_zf_stranded) #89031 B peaks can be projected to ZF

# Export for IGV
export(a_to_zf_stranded, "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/aPeaksToZf_stranded.bed")
export(b_to_zf_stranded, "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/bPeaksToZf_stranded.bed")

saveRDS(a_to_zf_stranded, "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/aPeaksToZf_stranded.rds")
saveRDS(b_to_zf_stranded, "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/bPeaksToZf_stranded.rds")


# Now the analysis with the unstranded information

# Total Ccarpio peaks to zf
names(peaks) <- peaks$Geneid
peaks_to_zf <- liftOver(peaks, zf_chain) # Ccarpio PADREs projected to zebrafish genome
peaks_to_zf <- reduce(peaks_to_zf, min.gap = 300)
elementNROWS(peaks_to_zf)
peaks_to_zf <- unlist(peaks_to_zf[elementNROWS(peaks_to_zf) == 1]) # to flatten a GRangesList into a simple GRanges, but only keeping the elements that successfully mapped to exactly one region
# To ensure you work only with high-confidence, uniquely mapped peaks after lifting over from one genome assembly to another.
length(peaks_to_zf) # 177902 PADREs from Ccarpio can be projected into zebrafish genome

# SubgA peaks to zf
a_to_zf <- liftOver(a_peaks, zf_chain) # SubgA PADREs projected to zebrafish genome
names(a_to_zf) <- a_peaks$Geneid
elementNROWS(a_to_zf)
a_to_zf <- reduce(a_to_zf, min.gap = 300)
elementNROWS(a_to_zf)
a_to_zf <- unlist(a_to_zf[elementNROWS(a_to_zf) == 1]) # 84730 PADREs from SubgA can be projected to zf genome before correction
length(a_to_zf)

# Checking if peaks have been correctly mapped to the corresponding chromosome in zf
zf2a_chr <- setNames(sub_genomes$A_ensembl_id, sub_genomes$danio_chr) # Map ZF -> A chromosome
a_chr <- zf2a_chr[as.character(seqnames(a_to_zf))] # Get matching A chromosome for each peak
a_chr_geneids <- split(mcols(a_peaks)$Geneid, as.character(seqnames(a_peaks))) # Create lookup: A chromosome -> Geneid list
peak_names <- names(a_to_zf) # Match each peak to its corresponding A-Geneid list

a_to_zf$chr_check <- mapply(function(chr, gid) { # Fast vectorized check
  if (is.na(chr) || is.na(gid)) return(NA)
  gid %in% a_chr_geneids[[chr]]
}, chr = a_chr, gid = peak_names)

table(a_to_zf$chr_check) # FALSE = 2691, TRUE = 81225, NA = 814 --> 814 A peaks mapped to scaffolds of zf that do not appear in the sub_genomes files
#sum(is.na(a_to_zf$chr_check))
#a_to_zf[which(is.na(a_to_zf$chr_check))]
#a_peaks[a_peaks$Geneid == "Peak_9018",]
#sub_genomes[sub_genomes$A_ensembl_id== "CAJNDQ010000003.1",] # danio_chr 16
a_to_zf <- a_to_zf %>%
    mutate(chr_check = ifelse(is.na(chr_check), FALSE, chr_check))
a_to_zf <- a_to_zf[a_to_zf$chr_check == TRUE,] # Filter the peaks correctly mapped
length(a_to_zf) # 81225 A peaks projected to zf

# SubgB peaks to zf
b_to_zf <- liftOver(b_peaks, zf_chain) # SubgB PADREs projected to zebrafish genome
names(b_to_zf) <- b_peaks$Geneid
elementNROWS(b_to_zf)
b_to_zf <- reduce(b_to_zf, min.gap = 300)
elementNROWS(b_to_zf)
b_to_zf <- unlist(b_to_zf[elementNROWS(b_to_zf) == 1]) # 93092 PADREs from SubgB can be projected to zf genome before correction
length(b_to_zf)

# Checking if peaks have been correctly mapped to the corresponding chromosome in zf
zf2b_chr <- setNames(sub_genomes$B_ensembl_ID, sub_genomes$danio_chr) # Map ZF -> B chromosome
b_chr <- zf2b_chr[as.character(seqnames(b_to_zf))] # Get matching B chromosome for each peak
b_chr_geneids <- split(mcols(b_peaks)$Geneid, as.character(seqnames(b_peaks))) # Create lookup: B chromosome -> Geneid list
peak_names <- names(b_to_zf) # Match each peak to its corresponding A-Geneid list

b_to_zf$chr_check <- mapply(function(chr, gid) { # Fast vectorized check
  if (is.na(chr) || is.na(gid)) return(NA)
  gid %in% b_chr_geneids[[chr]]
}, chr = b_chr, gid = peak_names)

table(b_to_zf$chr_check) # FALSE = 3167, TRUE = 89040, NA = 885 --> 885 A peaks mapped to scaffolds of zf that do not appear in the sub_genomes files
sum(is.na(b_to_zf$chr_check))

b_to_zf <- b_to_zf %>%
    mutate(chr_check = ifelse(is.na(chr_check), FALSE, chr_check))
b_to_zf <- b_to_zf[b_to_zf$chr_check == TRUE,] # Filter the peaks correctly mapped
length(b_to_zf) #89040 B peaks can be projected to ZF

# Export for IGV
export(a_to_zf, "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/aPeaksToZf.bed")
export(b_to_zf, "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/bPeaksToZf.bed")
saveRDS(a_to_zf, "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/aPeaksToZf.rds")
saveRDS(b_to_zf, "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/bPeaksToZf.rds")


# Look for common projected peaks to zf between both subgenomes
length(findOverlaps(a_to_zf, b_to_zf)) #25795
commonProj_peaks <- findOverlaps(a_to_zf, b_to_zf) # Common peaks that can be projected to ZF. Doesn't mean that ZF has a peak there

aPeaksToZfOverlB <- subsetByOverlaps(a_to_zf, b_to_zf) # To then check that subgenomes overlapping with Zf are really specific to the subgenome
bPeaksToZfOverlA <- subsetByOverlaps(b_to_zf, a_to_zf)

length(aPeaksToZfOverlB) # 51649
length(bPeaksToZfOverlA) # 51576

# Overlapping peaks
zf_cPADREs <- import("http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/prim5_cPADREs.bed")
export(zf_cPADREs, "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/ZfPeaks.bed")
length(zf_cPADREs) # 133147

countOverlaps(peaks_to_zf, zf_cPADREs) # this is not working because we have different sequence levels

seqlevels(zf_cPADREs)
seqlevels(peaks_to_zf)

seqlevels(zf_cPADREs) <- gsub( ".*_", "", seqlevels(zf_cPADREs))
seqlevels(zf_cPADREs) <- gsub( "chr", "", seqlevels(zf_cPADREs))
seqlevels(zf_cPADREs) <- gsub( "v", ".", seqlevels(zf_cPADREs)) 

# let's do a check up before overlaping again
common_seqlevels <- intersect(seqlevels(zf_cPADREs), seqlevels(peaks_to_zf))

length(seqlevels(zf_cPADREs))
length(seqlevels(peaks_to_zf)) 
length(common_seqlevels)

length(subsetByOverlaps(peaks_to_zf, zf_cPADREs)) #110577
length(subsetByOverlaps(a_to_zf, zf_cPADREs)) # 52257 overlapping A peaks to zf peaks
length(subsetByOverlaps(b_to_zf, zf_cPADREs)) # 56152 overlapping B peaks to zf peaks

a_overlaps <- subsetByOverlaps(a_to_zf, zf_cPADREs)
b_overlaps <- subsetByOverlaps(b_to_zf, zf_cPADREs)



# Common overlaps between A, B and ZF
# In order to be a common overlap A and B peaks need to overlap with ZF and to be in common peaks list
head(zf_cPADREs)
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/common_peaks_id.RData") # common peaks between subgenome A and B
head(common_peaks_id)
nrow(common_peaks_id) # 60810

sum(countOverlaps(a_overlaps, b_overlaps)>0) # 39132 
sum(countOverlaps(b_overlaps, a_overlaps)>0) # 39086

a_common <- subsetByOverlaps(a_overlaps, b_overlaps)

a_common <- a_common %>%
    mutate(reciprocal = ifelse(names(a_common) %in% common_peaks_id$a_peak_id, TRUE, FALSE))
table(a_common$reciprocal) # FALSE = 4797;  TRUE = 34335; -> 34335 A peaks overlapping both B peaks and zf peaks
# Because it is possible that the projections of both subgenomes to zf overlap, but the peaks don't overlap between them 
a_common <- a_common %>% filter(reciprocal == TRUE)
length(a_common) # 34335
head(a_common)
head(common_peaks_id)

b_common <- subsetByOverlaps(b_overlaps, a_overlaps)
b_common <- b_common %>%
    mutate(reciprocal = ifelse(names(b_common) %in% common_peaks_id$b_peak_id, TRUE, FALSE))
table(b_common$reciprocal) # FALSE = 4800; TRUE = 34286 -> 34286 B peaks overlapping both A peaks and ZF peaks
b_common <- b_common %>% filter(reciprocal == TRUE)   
length(b_common) # 34286

# Export common peaks for heatmaps
export(a_common, "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/a_common.bed", format = "BED") # A peaks to zf that are also in b
export(b_common, "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/b_common.bed", format = "BED") # B peaks to zf that are also in a
saveRDS(a_common, "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/a_common.rds")
saveRDS(b_common, "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/b_common.rds")

# Let's explore the rest of projections that doesn't have triple overlap
otherProj_a <- a_to_zf[!(names(a_to_zf) %in% names(a_common)),] # 46890
length(otherProj_a)
length(a_to_zf)-length(a_common)

otherProj_b <- b_to_zf[!(names(b_to_zf) %in% names(b_common)),] # 54754
length(otherProj_b)
length(b_to_zf)-length(b_common)

a_overlap_zf <- subsetByOverlaps(otherProj_a, zf_cPADREs) # 17922
length(a_overlap_zf)
a_nonOverlap_zf <- otherProj_a[!(names(otherProj_a) %in% names(a_overlap_zf)),] # 28968 A peaks projected to zf but not overlapping
length(a_nonOverlap_zf)

b_overlap_zf <- subsetByOverlaps(otherProj_b, zf_cPADREs) # 21866
length(b_overlap_zf)
b_nonOverlap_zf <- otherProj_b[!(names(otherProj_b) %in% names(b_overlap_zf)),] # 32888 A peaks projected to zf but not overlapping
length(b_nonOverlap_zf)

aPeaksToB <- import("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/aPeaksToB.bed")
bPeaksToA <- import("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/bPeaksToA.bed")

a_overlap_zf_projB <- a_overlap_zf[names(a_overlap_zf) %in% aPeaksToB$name, ] # 13182
a_overlap_zf_NotProjB <- a_overlap_zf[!(names(a_overlap_zf) %in% aPeaksToB$name), ] # 4740
length(a_overlap_zf_projB) + length(a_overlap_zf_NotProjB)

b_overlap_zf_projA <- b_overlap_zf[names(b_overlap_zf) %in% bPeaksToA$name, ] # 16537
b_overlap_zf_NotProjA <- b_overlap_zf[!(names(b_overlap_zf) %in% bPeaksToA$name), ] # 5329
length(b_overlap_zf_projA) + length(b_overlap_zf_NotProjA)

# Let's explore the non projected
a_nonProjZf <- a_peaks[!(a_peaks$Geneid %in% names(a_to_zf)),] # 40777
length(a_nonProjZf)
a_nonProjZf_projB <- a_nonProjZf[a_nonProjZf$Geneid %in% aPeaksToB$name, ] # 17165
a_nonProjZf_NotProjB <- a_nonProjZf[!(a_nonProjZf$Geneid %in% aPeaksToB$name), ] # 23612
length(a_nonProjZf_projB) + length(a_nonProjZf_NotProjB)

b_nonProjZf <- b_peaks[!(b_peaks$Geneid %in% names(b_to_zf)),] # 43234
length(b_nonProjZf)
b_nonProjZf_projA <- b_nonProjZf[b_nonProjZf$Geneid %in% bPeaksToA$name, ] # 18948
b_nonProjZf_NotProjA <- b_nonProjZf[!(b_nonProjZf$Geneid %in% bPeaksToA$name),] # 24286
length(b_nonProjZf_projA) + length(b_nonProjZf_NotProjA)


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
sum(is.na(a_homology$zf_homology))
table(a_homology$zf_homology)
sum(is.na(a_homology$zf_homo_simplified))
table(a_homology$zf_homo_simplified)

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
sum(is.na(b_homology))
table(b_homology$zf_homology)
sum(is.na(b_homology$zf_homo_simplified))
table(b_homology$zf_homo_simplified)

peaks_homology <- c(a_homology, b_homology)

saveRDS(peaks_homology, file = "/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/peaks_homology.rds")
#peaks_homology <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/peaks_homology.rds")
length(peaks_homology)
length(a_peaks)+length(b_peaks)
sum(is.na(peaks_homology$zf_homology))

test <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/peaks_homology.rds")

table(test$zf_homo_simplified)

#### Barplot ####
head(peaks_homology)

nA <- peaks_homology %>%
  as.data.frame() %>%
  filter(subgenome == "A") %>%
  nrow()

nB <- peaks_homology %>%
  as.data.frame() %>%
  filter(subgenome == "B") %>%
  nrow()


paper_colors <- c("#FF7F00", "#33A02C", "#6A3D9A", "#1F78B4")

httpgd::hgd()
peaks_homology %>%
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
    geom_text(aes(label = Freq), position = position_stack(vjust = 0.5), size = 8) +
    scale_y_continuous(labels = ~ format(.x, scientific = FALSE)) + 
    scale_fill_manual(values = paper_colors)




############################################################
a_peaks <- a_peaks %>%
  mutate(homology = ifelse(Geneid %in% names(a_common), "Common overlap",
                      ifelse(Geneid %in% names(a_overlaps), "Overlap", 
                        ifelse(Geneid %in% names(a_to_zf), "Projected", "Not projected"))))
table(a_peaks$homology)

b_peaks <- b_peaks %>%
  mutate(homology = ifelse(Geneid %in% names(b_common), "Common overlap",
                      ifelse(Geneid %in% names(b_overlaps), "Overlap", 
                        ifelse(Geneid %in% names(b_to_zf), "Projected", "Not projected"))))
table(b_peaks$homology)

# Check if the overlaps that are not common are exclusive for that subgenome
a_excl_overlaps <- a_peaks %>%
  filter(homology == "Overlap")

b_excl_overlaps <- b_peaks %>%
  filter(homology == "Overlap")

a_peaks_to_b <- import("/home/apardo/Ccarpio/damir_paper/bed_files/aPeaksToB.bed")
b_peaks_to_a <- import("/home/apardo/Ccarpio/damir_paper/bed_files/bPeaksToA.bed")

length(subsetByOverlaps(a_excl_overlaps, b_peaks_to_a)) # 761 out of 23874 
length(subsetByOverlaps(b_excl_overlaps, a_peaks_to_b)) # 629 out of 27166 

a_to_check <- subsetByOverlaps(a_excl_overlaps, b_peaks_to_a)
b_to_check <- subsetByOverlaps(b_excl_overlaps, a_peaks_to_b)
 
 # Check in browser
export(a_to_check, "/home/apardo/Ccarpio/damir_paper/bed_files/aToCheck.bed", format = "BED")
export(b_to_check, "/home/apardo/Ccarpio/damir_paper/bed_files/bToCheck.bed", format = "BED")

# To check
a_to_zf[names(a_to_zf)== "Peak_9046"]
a_to_zf[names(a_to_zf)== "Peak_129988"] 
a_to_zf[names(a_to_zf)== "Peak_130005"] # Aquest si que realment overlapa amb un B peak pero el B peak no overlapa amb Zf









# Merge peaks and make barplot
df_peaks <- c(a_peaks, b_peaks) %>%
  as.data.frame() %>%
  mutate(homology = factor(homology, levels = c("Common overlap", "Overlap", "Projected", "Not projected"))) %>%
  group_by(subgenome, homology) %>%
  summarise(N_peaks = dplyr::n()) %>%
  ungroup() 
  
  labels <- df_peaks %>%
  group_by(subgenome)%>%
  summarise(N_peaks = N_peaks,
            N_subgen = sum(N_peaks),
            perc = round(N_peaks/N_subgen*100, 1)) %>%
  ungroup()%>%
  mutate(label = paste0(N_peaks, " (", perc, "%)"))

df_peaks <- df_peaks %>%
  left_join(labels[, c("N_peaks", "label")], by = "N_peaks")

# Save plot
pdf("/home/apardo/Ccarpio/damir_paper/carpToZf/plots/barplot_projections.pdf", height = 3, width = 5)
httpgd::hgd()
df_peaks %>%
        ggplot( aes(x = subgenome, y = N_peaks, fill = homology, label = label)) + 
        geom_bar(stat = "identity") +
        theme_minimal() +
        labs(x = "Subgenomes", y = "Number of Peaks", fill = "Homology group") +
        geom_text(size = 3, position = position_stack(vjust = 0.5)) 
dev.off()


