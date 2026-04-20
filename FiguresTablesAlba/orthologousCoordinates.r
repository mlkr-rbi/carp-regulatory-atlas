#######################################################################################
#                        Create dataset with orthologous coordinates                   #
#######################################################################################
# Version: 1
# Created: 02-Apr-2026
# Context: Create dataset with information about orthologous coordinates for carp and zebrafish

library(tidyverse)
library(readr)
library(GenomicRanges)
library(data.table)
library(rtracklayer)


# Load original coordinates with orthology classification
peaks_homology <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/peaks_homology.rds")
table(peaks_homology$zf_homo_simplified)

peaks_homology2 <- peaks_homology %>%
    as.data.frame() %>%
    mutate(homology = ifelse(zf_homo_simplified == "NotProjectedZf", "Non-orthologous PADREs",
                                    ifelse(zf_homo_simplified == "OverlapCarpZf", "Orthologous and homeologous PADREs",
                                      ifelse(zf_homo_simplified == "OverlapZf", "Orthologous PADREs",
                                        ifelse(zf_homo_simplified == "ProjectedZf", "Orthologous regions", NA)))),
            homology = factor(homology, levels = c("Orthologous and homeologous PADREs", "Orthologous PADREs", "Orthologous regions", "Non-orthologous PADREs"))) %>%
    select(Geneid, seqnames:strand, subgenome, homology)

head(peaks_homology2)


# Load projected coordinates
a_to_zf <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/aPeaksToZf.rds")
b_to_zf <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/out_data/bPeaksToZf.rds")

a_to_zf_df <- a_to_zf %>%
    as.data.frame() %>%
    mutate(Geneid = row.names(.)) %>%
    dplyr::rename(homolog_seqnames = seqnames,
           homolog_start = start,
           homolog_end = end,
           homolog_width = width,
           homolog_strand = strand) %>%
    select(Geneid, homolog_seqnames, homolog_start, homolog_end, homolog_width, homolog_strand)

head(a_to_zf_df)

b_to_zf_df <- b_to_zf %>%
    as.data.frame() %>%
    mutate(Geneid = row.names(.)) %>%
    dplyr::rename(homolog_seqnames = seqnames,
           homolog_start = start,
           homolog_end = end,
           homolog_width = width, 
           homolog_strand = strand) %>%
    select(Geneid, homolog_seqnames, homolog_start, homolog_end, homolog_width, homolog_strand)

head(b_to_zf_df)

#projected_peaks <- rbind(a_to_zf_df, b_to_zf_df)
#head(projected_peaks)
#
## Joing original coordinates with homologous coordinates
#orthologous_coordinates <- peaks_homology2 %>%
#    left_join(projected_peaks, by = "Geneid")
#
#head(orthologous_coordinates)
#orthologous_coordinates[440:445,]
#nrow(orthologous_coordinates)
#
## Save output
#write_csv(orthologous_coordinates, "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/tables/orthologous_coordinates.csv")



# Load original peaks
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/data/padres_classes.RData")

a_peaks <- padres$Dome_10[which(padres$Dome_10$subgenome == "A")]
b_peaks <- padres$Dome_10[which(padres$Dome_10$subgenome == "B")]
zf_cPADREs <- import("http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/prim5_cPADREs.bed")
class(zf_cPADREs)
seqnames(zf_cPADREs)
seqlevels(zf_cPADREs) <- gsub( ".*_", "", seqlevels(zf_cPADREs))
seqlevels(zf_cPADREs) <- gsub( "chr", "", seqlevels(zf_cPADREs))
seqlevels(zf_cPADREs) <- gsub( "v", ".", seqlevels(zf_cPADREs)) 
mcols(zf_cPADREs)$Geneid <- rownames(as.data.frame(zf_cPADREs))

# Get orthol PADREs
orthologPADRE_zf_to_A <- subsetByOverlaps(zf_cPADREs, GRanges(a_to_zf_df)) # 51672
orthologPADRE_zf_to_B <- subsetByOverlaps(zf_cPADREs, GRanges(b_to_zf_df)) # 55494


# Find corresponding IDs (Zf homelologous to A)
matches_zf <- findOverlaps(zf_cPADREs, GRanges(a_to_zf_df))
length(matches_zf) # 53216

# Get indexes
zf_match_idx <- queryHits(matches_zf)  # Indexes of zf_peaks
a_match_idx <- subjectHits(matches_zf)    # Indexes of a_peaks_to_zf
head(zf_match_idx)

# Extract original ids
zf_match_ids <- mcols(zf_cPADREs)$Geneid[zf_match_idx]
a_match_ids <- names(GRanges(a_to_zf_df))[a_match_idx]
length(zf_match_ids)

# Build a data.frame
matching_peaks_Zf_to_A <- data.frame(
  Geneid = a_match_ids,
  orthologous_peak = zf_match_ids)

head(matching_peaks_Zf_to_A)

a_peaks_to_zf_df2 <- a_to_zf_df %>%
    left_join(matching_peaks_Zf_to_A, by = "Geneid")

nrow(a_to_zf_df)
head(a_to_zf_df)
nrow(a_peaks_to_zf_df2)
head(a_peaks_to_zf_df2)


# Find corresponding IDs (Zf homelologous to B)
matches_zf <- findOverlaps(zf_cPADREs, GRanges(b_to_zf_df))
length(matches_zf) # 57194

# Get indexes
zf_match_idx <- queryHits(matches_zf)  # Indexes of zf_peaks
b_match_idx <- subjectHits(matches_zf)    # Indexes of b_peaks_to_zf
head(zf_match_idx)

# Extract original ids
zf_match_ids <- mcols(zf_cPADREs)$Geneid[zf_match_idx]
b_match_ids <- names(GRanges(b_to_zf_df))[b_match_idx]
length(zf_match_ids)

# Build a data.frame
matching_peaks_Zf_to_B <- data.frame(
  Geneid = b_match_ids,
  orthologous_peak = zf_match_ids)

head(matching_peaks_Zf_to_B)

b_peaks_to_zf_df2 <- b_to_zf_df %>%
    left_join(matching_peaks_Zf_to_B, by = "Geneid")

nrow(b_to_zf_df)
head(b_to_zf_df)
nrow(b_peaks_to_zf_df2)
head(b_peaks_to_zf_df2)


projected_peaks <- rbind(a_peaks_to_zf_df2, b_peaks_to_zf_df2)
head(projected_peaks)

# Joing original coordinates with orthologous coordinates
orthologous_coordinates <- peaks_homology2 %>%
    left_join(projected_peaks, by = "Geneid")

head(orthologous_coordinates)
orthologous_coordinates[440:445,]
nrow(orthologous_coordinates)
table(orthologous_coordinates$homology)

# Checks
orthologous_coordinates %>%
    filter(homology == "Orthologous and homeologous PADREs") %>%
    summarise(n = n(), na = sum(is.na(orthologous_peak)), dup = sum(duplicated(Geneid)))

orthologous_coordinates %>%
    filter(homology == "Orthologous PADREs") %>%
    summarise(n = n(), na = sum(is.na(orthologous_peak)), dup = sum(duplicated(Geneid)))

orthologous_coordinates %>%
    filter(homology == "Orthologous regions") %>%
    summarise(n = n(), na = sum(is.na(orthologous_peak)))

orthologous_coordinates %>%
    filter(homology == "Non-orthologous PADREs") %>%
    summarise(n = n(), na = sum(is.na(orthologous_peak)))

head(orthologous_coordinates)



# Add PADREs names for all stages
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/data/padres_classes.RData")
padres
names(padres) <- c("01_Late_blastula", "03_Early_segmentation",  "05_Late_segmentation",
                   "04_Mid_segmentation", "06_Prehatching", "02_Gastrula")

str(padres)

# keep columns of interest
keep_cols <- c("Geneid", "name")

padres_reduced <- lapply(padres, function(gr) {
  mcols(gr) <- mcols(gr)[, keep_cols, drop = FALSE]
  gr
})

# Collapse all stages into one data frame adding the columns stage
padres_df <- rbindlist(lapply(names(padres_reduced), function(stg) {
  gr <- padres_reduced[[stg]]
  mcols(gr)$stage <- stg
  as.data.frame(gr)
}))

padres_names <- padres_df %>%
    select(Geneid, name, stage) %>%
    filter(Geneid %in% orthologous_coordinates$Geneid) %>% # because we have padres in scaffolds and MT that were not used for the analysis
    as.data.frame()

head(padres_names)
class(padres_names)
class(orthologous_coordinates)
head(orthologous_coordinates)

## Merge info
orthologous_coordinates_allStages <- orthologous_coordinates %>%
        left_join(padres_names, by = "Geneid") %>%
        dplyr::rename(PADRE = name)
head(orthologous_coordinates_allStages)

## Add PADRES info for the orthologous
track_files <- list(`01_Late_blastula` = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/dome_cPADREs.bed",
                    `03_Early_segmentation` = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/Hpf12_cPADREs.bed",
                    `05_Late_segmentation` = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/prim5_cPADREs.bed",
                    `06_Prehatching` = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/longPec_cPADREs.bed",
                    `02_Gastrula` = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/Epi75_cPADREs.bed") # We don't have mid somites
allZf_cPADREs <- lapply(track_files, import)
lapply(allZf_cPADREs, length)

orth_padres <- lapply(allZf_cPADREs, function(stage) {
    # Fix seqnames
    seqlevels(stage) <- gsub( ".*_", "", seqlevels(stage))
    seqlevels(stage) <- gsub( "chr", "", seqlevels(stage))
    seqlevels(stage) <- gsub( "v", ".", seqlevels(stage)) 

    # Add Geneid
    mcols(stage)$Geneid <- rownames(as.data.frame(stage))

    stage_reduced <- stage %>% 
    as.data.frame() %>%
        dplyr::rename(orthologous_peak = Geneid, orthologous_PADRE = name) %>%
        GRanges()

    return(stage_reduced)

})

class(orth_padres[[1]])

# keep columns of interest
keep_cols <- c("orthologous_peak", "orthologous_PADRE")

orth_padres_reduced <- lapply(orth_padres, function(gr) {
  mcols(gr) <- mcols(gr)[, keep_cols, drop = FALSE]
  gr
})

# Collapse all stages into one data frame adding the columns stage
orth_padres_df <- rbindlist(lapply(names(orth_padres_reduced), function(stg) {
  gr <- orth_padres_reduced[[stg]]
  mcols(gr)$stage <- stg
  as.data.frame(gr)
}))

head(orth_padres_df)
orth_padres_df2 <- orth_padres_df %>%
    select(orthologous_peak, stage, orthologous_PADRE)


orthologous_coordinates_allStages2 <- orthologous_coordinates_allStages %>%
    left_join(orth_padres_df2, by = c("orthologous_peak", "stage")) %>%
    select(Geneid:homology, stage, PADRE, orthologous_peak, 
           homolog_seqnames:homolog_strand, orthologous_PADRE) %>%
    dplyr::rename(orthology = homology, orthologous_seqnames = homolog_seqnames, 
                  horthologous_start = homolog_start, orthologous_end = homolog_end, 
                  orthologous_width = homolog_width, orthologous_strand = homolog_strand)
head(orthologous_coordinates_allStages2)
orthologous_coordinates_allStages2[3455:3460,]

# Export
write.csv(orthologous_coordinates_allStages2, "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/tables/orthologous_coordinates_allStages.csv", row.names = FALSE)
write.csv2(orthologous_coordinates_allStages2, "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/tables/orthologous_coordinates_allStages.csv", row.names = FALSE)

 