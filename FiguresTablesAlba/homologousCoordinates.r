#######################################################################################
#                        Create dataset with homeologous coordinates                   #
#######################################################################################
# Version: 1
# Created: 02-Apr-2026
# Context: Create dataset with information about hoemologous coordinates for the subgenomes of carp

library(tidyverse)
library(readr)
library(GenomicRanges)
library(data.table)

# Load original coordinates with homology classification
GR_homology <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/GR_homology2.rds") # Homoloy data
table(as.data.frame(GR_homology$homology))

GR_PADREs <- GR_homology %>%
    as.data.frame() %>%
    select(-name) %>%
    mutate(homology = ifelse(homology == "Not projected", "Singleton PADREs",
                        ifelse(homology == "Projected with overlap", "Homeologous PADREs",
                          ifelse(homology == "Projected without overlap", "Homeologous regions",
                            ifelse(homology == "Reciprocal overlap", "Homeologous PADREs", NA))))) %>%
    select(Geneid, seqnames:strand, subgenome, homology)

head(GR_PADREs)


# Load projected coordinates
a_peaks_to_b <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/a_peaks_to_b.rds")
b_peaks_to_a <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/b_peaks_to_a.rds")

a_peaks_to_b_df <- a_peaks_to_b %>%
    as.data.frame() %>%
    mutate(Geneid = row.names(.)) %>%
    dplyr::rename(homolog_seqnames = seqnames,
           homolog_start = start,
           homolog_end = end,
           homolog_width = width,
           homolog_strand = strand) %>%
    select(Geneid, homolog_seqnames, homolog_start, homolog_end, homolog_width, homolog_strand)

head(a_peaks_to_b_df)

b_peaks_to_a_df <- b_peaks_to_a %>%
    as.data.frame() %>%
    mutate(Geneid = row.names(.)) %>%
    dplyr::rename(homolog_seqnames = seqnames,
           homolog_start = start,
           homolog_end = end,
           homolog_width = width, 
           homolog_strand = strand) %>%
    select(Geneid, homolog_seqnames, homolog_start, homolog_end, homolog_width, homolog_strand)

# Load original peaks
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/data/padres_classes.RData")

a_peaks <- padres$Dome_10[which(padres$Dome_10$subgenome == "A")]
b_peaks <- padres$Dome_10[which(padres$Dome_10$subgenome == "B")]

strand(a_peaks) <- "*"
strand(b_peaks) <- "*"

# Get homelogous PADREs
homeologPADRE_B_to_A <- subsetByOverlaps(b_peaks, a_peaks_to_b) # 64203
homeologPADRE_A_to_B <- subsetByOverlaps(a_peaks, b_peaks_to_a) # 65016

# Find corresponding IDs (B homelologous to A)
matches_b <- findOverlaps(b_peaks, a_peaks_to_b)
length(matches_b) # 65745

# Get indexes
b_match_idx <- queryHits(matches_b)  # Indexes of b_peaks
a_match_idx <- subjectHits(matches_b)    # Indexes of a_peaks_to_b

# Extract original ids
b_match_ids <- mcols(b_peaks)$Geneid[b_match_idx]
a_match_ids <- names(a_peaks_to_b)[a_match_idx]


# Build a data.frame
matching_peaks_B_to_A <- data.frame(
  Geneid = a_match_ids,
  homeologous_peak = b_match_ids)

head(matching_peaks_B_to_A)
a_peaks[a_peaks$Geneid == "Interval_36133",]

a_peaks_to_b_df2 <- a_peaks_to_b_df %>%
    left_join(matching_peaks_B_to_A, by = "Geneid")

nrow(a_peaks_to_b_df)
nrow(a_peaks_to_b_df2)
head(a_peaks_to_b_df2)


# Find corresponding IDs (A homelologous to B)
matches_a <- findOverlaps(a_peaks, b_peaks_to_a)
length(matches_a) # 66620

# Get indexes
a_match_idx <- queryHits(matches_a)  # Indexes of a_apeaks
b_match_idx <- subjectHits(matches_a)    # Indexes of b_peaks_to_a

# Extract original ids
a_match_ids <- mcols(a_peaks)$Geneid[a_match_idx]
b_match_ids <- names(b_peaks_to_a)[b_match_idx]


# Build a data.frame
matching_peaks_A_to_B <- data.frame(
  Geneid = b_match_ids,
  homeologous_peak = a_match_ids)

b_peaks_to_a_df2 <- b_peaks_to_a_df %>%
    left_join(matching_peaks_A_to_B, by = "Geneid")

nrow(b_peaks_to_a_df)
nrow(b_peaks_to_a_df2)
head(b_peaks_to_a_df2)


projected_peaks <- rbind(a_peaks_to_b_df2, b_peaks_to_a_df2)
head(projected_peaks)

# Joing original coordinates with homologous coordinates
homeologous_coordinates <- GR_PADREs %>%
    left_join(projected_peaks, by = "Geneid")

head(homeologous_coordinates)
homeologous_coordinates[440:445,]
nrow(homeologous_coordinates)
table(homeologous_coordinates$homology)

# Checks
homeologous_coordinates %>%
    filter(homology == "Homeologous PADREs") %>%
    summarise(n = n(), na = sum(is.na(homeologous_peak)), dup = sum(duplicated(Geneid)))

homeologous_coordinates %>%
    filter(homology == "Homeologous regions") %>%
    summarise(n = n(), na = sum(is.na(homeologous_peak)))

homeologous_coordinates %>%
    filter(homology == "Singleton PADREs") %>%
    summarise(n = n(), na = sum(is.na(homeologous_peak)))

missing <- homeologous_coordinates %>%
filter(homology == "Homeologous PADREs",
        is.na(homeologous_peak))
head(missing)

# Save output
#write_csv(homeologous_coordinates, "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure4/tables/homeologous_coordinates.csv")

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
    filter(Geneid %in% homeologous_coordinates$Geneid) # because we have padres in scaffolds and MT that were not used for the analysis
head(padres_names)

## Merge info
homeologous_coordinates_allStages <- homeologous_coordinates %>%
        left_join(padres_names, by = "Geneid")

## Add PADRES info for the homeologous
homeo_padres <- padres_names %>%
  dplyr::rename(homeologous_peak = Geneid, homeologous_PADRE = name)
head(homeo_padres)

homeologous_coordinates_allStages2 <- homeologous_coordinates_allStages %>%
    dplyr::rename(PADRE = name) %>%
    left_join(homeo_padres, by = c("homeologous_peak", "stage")) %>%
    select(Geneid:homology, stage, PADRE, homeologous_peak, homolog_seqnames:homolog_strand, homeologous_PADRE) %>%
    dplyr::rename(homeology = homology, homeologous_seqnames = homolog_seqnames, homeologous_start = homolog_start,
                  home0logous_end = homolog_end, homeologous_width = homolog_width, homeologous_strand = homolog_strand)
head(homeologous_coordinates_allStages2)

nrow(homeologous_coordinates_allStages) # 1525656 = 254276*6 --> We have 1538094 because some peaks are duplicated because they overlap with more than inw homeologous padre
head(homeologous_coordinates_allStages)
homeologous_coordinates_allStages2[4455:4460,]

# Export
write.csv2(homeologous_coordinates_allStages2, "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure4/tables/homeologous_coordinates_allStages.csv", row.names = FALSE)
 