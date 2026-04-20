#######################################################################################
#                               Projections with permissive set                      #
#######################################################################################
# Version: 3
# Created: 27-Oct-2025
# Context: projections between subgenomes of C.carpio to find overlaps between regulatory 
#          elements and comparing ATAC signals score
# Update: correct the errors with the strands

#### Packages ####
library(tidyverse)
library(plyranges)
library(rtracklayer)
library(CNEr)
library(kohonen)
library(aweSOM)
library(ChIPseeker)
library(GenomicFeatures)
library(CAGEr)
library(genomation)
library(RColorBrewer)
 
#### Preparing data ####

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

#atac_expression <- read_tsv("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/consensus_padres.featureCounts.txt", comment = "#") # Peaks with open chromatin
atac_expression <- read_tsv("/home/apardo/Ccarpio/damir_paper/permissiveSet/data/consensus_peaks.mRp.clN.featureCounts.txt", comment = "#")
nrow(atac_expression)


stage_expression <- atac_expression
enumerated_stages <- paste0(c("03_", "02_", "01_", "05_", "04_", "06_"),
                                             str_remove(basename( #basename takes just the filename from a path
                                               colnames(stage_expression)[7:12]), "_merged.bam"))
colnames(stage_expression)[7:12] <- enumerated_stages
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

save(padres, file = "/home/apardo/Ccarpio/damir_paper/permissiveSet/data/padres_classes.RData")
save(padres, file = "/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/padres_classes.RData")

a_peaks <- padres$Dome_10[which(padres$Dome_10$subgenome == "A")]
b_peaks <- padres$Dome_10[which(padres$Dome_10$subgenome == "B")]

a_peaks <- a_peaks %>% dplyr::select(Geneid, subgenome, name)
b_peaks <- b_peaks %>% dplyr::select(Geneid, subgenome, name)

write.table(as.data.frame(a_peaks), file = "/home/apardo/Ccarpio/damir_paper/permissiveSet/data/a_all_fields.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(as.data.frame(b_peaks), file = "/home/apardo/Ccarpio/damir_paper/permissiveSet/data/b_all_fields.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

length(peaks) # 146333 / 255028
length(a_peaks) # subgA has 69524 peaks=PADREs / 122002
length(b_peaks) # subgB has 76381 peaks=PADREs / 132274
length(a_peaks) + length(b_peaks) # 145905 peaks between subgenomes / 254276

length(unique(seqnames(a_peaks))) # 25 -> So here scaffolds are chromosomes
length(unique(seqnames(b_peaks))) # 25 -> So here scaffolds are chromosomes
sum(unique(seqnames(a_peaks)) %in% unique(seqnames(b_peaks))) # just to make sure that seqnames in a_peaks is different from seqnames in b_peaks

# Turn the peaks data into unstranded to get a correct overlap
a_peaks_stranded <- a_peaks
b_peaks_stranded <- b_peaks

strand(a_peaks) <- "*"
strand(b_peaks) <- "*"

#### Projections between subgenomes ####

aToB <- import.chain("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/a_to_b.stitched.liftOver")
bToA <- import.chain("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/b_to_a.stitched.liftOver")

# I will also save the information on the strand where they are projected even if I won't use it for now
a_peaks_to_b_stranded <- liftOver(a_peaks_stranded, aToB) # it maps each region in a_peaks to its corresponding region in genome B using the alignment info in the chain.
names(a_peaks_to_b_stranded) <- a_peaks_stranded$Geneid
a_peaks_to_b_stranded <- reduce(a_peaks_to_b_stranded, min.gapwidth = 300) # reduce merges nearby or overlapping genomic intervals in B. min.gapwidth = 300: two regions will be merged if they are separated by 300 bp or less

b_peaks_to_a_stranded <- liftOver(b_peaks_stranded, bToA) # it maps each region in b_peaks to its corresponding region in genome A using the alignment info in the chain.
names(b_peaks_to_a_stranded) <- b_peaks_stranded$Geneid 
b_peaks_to_a_stranded <- reduce(b_peaks_to_a_stranded, min.gapwidth = 300) # this overlaps genomic intervals in A

a_peaks_to_b_stranded <- unlist(a_peaks_to_b_stranded[elementNROWS(a_peaks_to_b_stranded) == 1]) # 55541 peaks--> 55541 PADREs from subgA can be projected to subgB / 99197
b_peaks_to_a_stranded <- unlist(b_peaks_to_a_stranded[elementNROWS(b_peaks_to_a_stranded) == 1])
length(a_peaks_to_b_stranded)
length(b_peaks_to_a_stranded)

saveRDS(a_peaks_to_b_stranded, "/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/a_peaks_to_b_stranded.rds")
saveRDS(b_peaks_to_a_stranded, "/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/b_peaks_to_a_stranded.rds")

# Now the analysis with the unstranded information
a_peaks_to_b <- liftOver(a_peaks, aToB) # it maps each region in a_peaks to its corresponding region in genome B using the alignment info in the chain.
names(a_peaks_to_b) <- a_peaks$Geneid
elementNROWS(a_peaks_to_b) # Most peaks have a number assigned that is higher than 1 --> They match multiple disjoint regions in genome B
a_peaks_to_b <- reduce(a_peaks_to_b, min.gapwidth = 300) # reduce merges nearby or overlapping genomic intervals in B. min.gapwidth = 300: two regions will be merged if they are separated by 300 bp or less
elementNROWS(a_peaks_to_b) # now most peaks match just one genomic region in B

b_peaks_to_a <- liftOver(b_peaks, bToA) # it maps each region in b_peaks to its corresponding region in genome A using the alignment info in the chain.
names(b_peaks_to_a) <- b_peaks$Geneid 
elementNROWS(b_peaks_to_a)
b_peaks_to_a <- reduce(b_peaks_to_a, min.gapwidth = 300) # this overlaps genomic intervals in A
elementNROWS(b_peaks_to_a)

a_peaks_to_b <- unlist(a_peaks_to_b[elementNROWS(a_peaks_to_b) == 1]) # 99209 peaks--> 99209 PADREs from subgA can be projected to subgB
b_peaks_to_a <- unlist(b_peaks_to_a[elementNROWS(b_peaks_to_a) == 1]) # 108139 peaks --> 108139 PADREs from subgB can be projected to subgA 

length(a_peaks_to_b)
length(b_peaks_to_a)


# Checking if peaks have been correctly mapped to the corresponding chromosome in the other subgenome
b2a_chr <- setNames(sub_genomes$A_ensembl_id, sub_genomes$B_ensembl_ID) # Map B -> A chromosome
a_chr <- b2a_chr[as.character(seqnames(a_peaks_to_b))] # Get matching A chromosome for each peak
a_chr_geneids <- split(mcols(a_peaks)$Geneid, as.character(seqnames(a_peaks))) # Create lookup: A chromosome -> Geneid list
peak_names <- names(a_peaks_to_b) # Match each peak to its corresponding A-Geneid list

a_peaks_to_b$chr_check <- mapply(function(chr, gid) { # Fast vectorized check
  if (is.na(chr) || is.na(gid)) return(NA)
  gid %in% a_chr_geneids[[chr]]
}, chr = a_chr, gid = peak_names)

table(a_peaks_to_b$chr_check) # FALSE = 8356, TRUE = 90853
a_peaks_to_b <- a_peaks_to_b[a_peaks_to_b$chr_check == TRUE,] # Filter the peaks correctly mapped
sum(duplicated(names(a_peaks_to_b)))

# Same for b_peaks_to_a
a2b_chr <- setNames(sub_genomes$B_ensembl_ID, sub_genomes$A_ensembl_id) # Map A -> B chromosome
b_chr <- a2b_chr[as.character(seqnames(b_peaks_to_a))] # Get matching B chromosome for each peak
b_chr_geneids <- split(mcols(b_peaks)$Geneid, as.character(seqnames(b_peaks))) # Create lookup: B chromosome -> Geneid list
peak_names <- names(b_peaks_to_a) # Match each peak to its corresponding B-Geneid list

b_peaks_to_a$chr_check <- mapply(function(chr, gid) { # Fast vectorized check
  if (is.na(chr) || is.na(gid)) return(NA)
  gid %in% b_chr_geneids[[chr]]
}, chr = b_chr, gid = peak_names)

table(b_peaks_to_a$chr_check) # FALSE = 8755, TRUE = 99384
b_peaks_to_a <- b_peaks_to_a[b_peaks_to_a$chr_check == TRUE,] # Filter the peaks correctly mapped

length(a_peaks_to_b) + length(b_peaks_to_a) # 90853 + 99384

# Save mapped coordinates
saveRDS(a_peaks_to_b, "/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/a_peaks_to_b.rds")
saveRDS(b_peaks_to_a, "/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/b_peaks_to_a.rds")

# Overlaps
sum(countOverlaps(a_peaks_to_b, b_peaks)>0) # 64799 PADREs from A are also in B 
sum(countOverlaps(b_peaks_to_a, a_peaks)>0) # 65493 PADREs from B are also in A 

a_overlaps <- subsetByOverlaps(a_peaks_to_b, b_peaks, ignore.strand=TRUE) # 64799 -> It's actually not necessary to add ignore.strand=TRUE because I have already changed the strand by "*"
b_overlaps <- subsetByOverlaps(b_peaks_to_a, a_peaks, ignore.strand=TRUE) # 65493

# Reciprocal overlaps
# Find matches between the lifted peaks
matches_b <- findOverlaps(a_peaks_to_b, b_peaks)
length(matches_b)

# Get indexes
a_match_idx <- queryHits(matches_b)    # Indexes of a_peaks_to_b
b_match_idx <- subjectHits(matches_b)  # Indexes of b_peaks

# Extract original ids
a_match_ids <- names(a_peaks_to_b)[a_match_idx]
b_match_ids <- mcols(b_peaks)$Geneid[b_match_idx]

# Build a data.frame
common_peaks_b <- data.frame(
  a_peak_id = a_match_ids,
  b_peak_id = b_match_ids) %>%
mutate(new_id = paste0("p_", str_replace(a_peak_id, "Interval_",""), "_", str_replace(b_peak_id, "Interval_","")))
head(common_peaks_b)
nrow(common_peaks_b)

# Find matches between the lifted peaks
matches_a <- findOverlaps(b_peaks_to_a, a_peaks)
length(matches_a)

# Get indexes
b_match_idx <- queryHits(matches_a)    # Indexes of b_peaks_to_a
a_match_idx <- subjectHits(matches_a)  # Indexes of a_peaks

# Extract original ids
b_match_ids <- names(b_peaks_to_a)[b_match_idx]
a_match_ids <- mcols(a_peaks)$Geneid[a_match_idx]

# Build a data.frame
common_peaks_a <- data.frame(
  a_peak_id = a_match_ids,
  b_peak_id = b_match_ids) %>%
mutate(new_id = paste0("p_", str_replace(a_peak_id, "Interval_",""), "_", str_replace(b_peak_id, "Interval_","")))

nrow(common_peaks_a)
head(common_peaks_a)
class(common_peaks_a)

#common_peaks_id <- common_peaks_b %>%
#        dplyr::select(new_id) %>%
#        inner_join(common_peaks_a, by = "new_id")

common_peaks_id <- common_peaks_b %>%
  dplyr::select(new_id) %>%
  inner_join(common_peaks_a, by = "new_id") %>%
  group_by(a_peak_id) %>% filter(dplyr::n() == 1) %>% ungroup() %>%
  group_by(b_peak_id) %>% filter(dplyr::n() == 1) %>% ungroup()

nrow(common_peaks_id)
head(common_peaks_id)

save(common_peaks_id, file = "/home/apardo/Ccarpio/damir_paper/permissiveSet/data/common_peaks_id.RData")
save(common_peaks_id, file = "/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/common_peaks_id.RData")
saveRDS(common_peaks_id, file= "/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/common_peaks_id.rds")


# For the final table for the paper
a_peaks_homol <- common_peaks_a %>%
  dplyr::rename(Geneid = a_peak_id, homolog_id = b_peak_id) %>%
  dplyr::select(Geneid, homolog_id)

b_peaks_homol <- common_peaks_b %>%
  dplyr::rename(Geneid = b_peak_id, homolog_id = a_peak_id) %>%
  dplyr::select(Geneid, homolog_id)

peaks_homolg_list <- rbind(a_peaks_homol, b_peaks_homol)
saveRDS(peaks_homolg_list, file = "/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/peaks_homolg_list.rds")

# reciprocal overlaps

a_reciprocal <- a_overlaps[names(a_overlaps) %in% common_peaks_id$a_peak_id]
b_reciprocal <- b_overlaps[names(b_overlaps) %in% common_peaks_id$b_peak_id]
length(a_reciprocal)

# Not projected peaks
a_not_in_b <- a_peaks[!(a_peaks$Geneid %in% names(a_peaks_to_b)), ] 
length(a_not_in_b) # 31149 peaks in A not found in B 

b_not_in_a <- b_peaks[!(b_peaks$Geneid %in% names(b_peaks_to_a)), ] 
length(b_not_in_a) # 32890 peaks in B not found in A 

# Export GR with homology info for further analysis
a_homology <- a_peaks %>% 
          mutate(homology = ifelse(Geneid %in% a_not_in_b$Geneid, "Not projected",
                            ifelse(Geneid %in% names(a_reciprocal), "Reciprocal overlap",
                                ifelse(Geneid %in% names(a_overlaps), "Projected with overlap",
                                    ifelse(Geneid %in% names(a_peaks_to_b), "Projected without overlap", NA))))) # 122002

b_homology <- b_peaks %>% 
          mutate(homology = ifelse(Geneid %in% b_not_in_a$Geneid, "Not projected",
                            ifelse(Geneid %in% names(b_reciprocal), "Reciprocal overlap",
                                ifelse(Geneid %in% names(b_overlaps), "Projected with overlap",
                                    ifelse(Geneid %in% names(b_peaks_to_a), "Projected without overlap", NA))))) # 132274

GR_homology <- bind_ranges(a_homology, b_homology) # 254276
GR_homology2 <- bind_ranges(a_homology, b_homology) # 254276

table(GR_homology2$homology) # The change in common id changes the Projected with overlap and Reciprocal overlap but it's not important because we then merge them

saveRDS(GR_homology, "/home/apardo/Ccarpio/damir_paper/bed_files/permissiveSet/GR_homology.rds")
saveRDS(GR_homology, "/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/GR_homology.rds")
saveRDS(GR_homology2, "/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/GR_homology2.rds")

# Export data for further analysis
export(a_peaks_to_b, "/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/aPeaksToB.bed", format = "BED")
export(b_peaks_to_a, "/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/bPeaksToA.bed", format = "BED")


#### Barplot ####
# Prepare df for plot
## A
a_plot <- a_peaks %>% 
          as.data.frame()%>%
          mutate(group = ifelse(Geneid %in% a_not_in_b$Geneid, "Not projected",
                            ifelse(Geneid %in% names(a_reciprocal), "Reciprocal overlap",
                                ifelse(Geneid %in% names(a_overlaps), "Projected with overlap",
                                    ifelse(Geneid %in% names(a_peaks_to_b), "Projected without overlap", NA))))) %>%
          dplyr::select(seqnames, Geneid, subgenome, group)

table(a_plot$group)
sum(is.na(a_plot$group))
head(a_plot)

## B
b_plot <- b_peaks %>% 
          as.data.frame()%>%
          mutate(group = ifelse(Geneid %in% b_not_in_a$Geneid, "Not projected",
                            ifelse(Geneid %in% names(b_reciprocal), "Reciprocal overlap",
                                ifelse(Geneid %in% names(b_overlaps), "Projected with overlap",
                                    ifelse(Geneid %in% names(b_peaks_to_a), "Projected without overlap", NA)))))%>%
          dplyr::select(seqnames, Geneid, subgenome, group)
table(b_plot$group)
sum(is.na(b_plot$group))
head(b_plot)

df_proj <- rbind(a_plot, b_plot) %>%
              mutate(group = factor(group, levels = c("Reciprocal overlap", "Projected with overlap", 
                                                      "Projected without overlap","Not projected" )),
                     Geneid = str_replace(Geneid, "Interval", "Peak"))

save(df_proj, file = "/home/apardo/Ccarpio/damir_paper/permissiveSet/data/df_proj.RData")
save(df_proj, file = "/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/df_proj.RData")

df_plot <- df_proj %>%
            group_by(subgenome, group) %>%
            summarise(N_peaks = dplyr::n())
                
head(df_proj)
head(df_plot)
table(df_proj$subgenome, df_proj$group)
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/data/df_str.RData")
head(df_str)

df_proj <- df_proj %>%
mutate(flag = paste0(seqnames, subgenome, group))

df_str <- df_str %>%
mutate(seqnames = str_replace(seqnames, "Q10", "Q01"),
       flag = paste0(seqnames, subgenome, group),
       in_perm = ifelse(flag %in% df_proj$flag, 1, 0))




# Save plot
pdf("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/plots/barplot_projections_permisive.pdf", height = 3, width = 5)
df_plot %>%
        ggplot( aes(x = subgenome, y = N_peaks, fill = group, label = N_peaks)) + 
        geom_bar(stat = "identity") +
        theme_minimal() +
        labs(x = "Subgenomes", y = "Number of Peaks", fill = "Homology group") +
        geom_text(size = 3, position = position_stack(vjust = 0.5)) 
dev.off()


#### Barplot v2 ####
# Prepare df for plot
## A
a_plot <- a_peaks %>% 
          as.data.frame()%>%
          mutate(group = ifelse(Geneid %in% a_not_in_b$Geneid, "Not projected",
                            ifelse(Geneid %in% names(a_reciprocal), "Reciprocal overlap",
                                ifelse(Geneid %in% names(a_overlaps), "Projected with overlap",
                                    ifelse(Geneid %in% names(a_peaks_to_b), "Projected without overlap", NA)))),
                   group2 = ifelse(group == "Reciprocal overlap", "Projected with overlap", group) ) %>%
          dplyr::select(seqnames, Geneid, subgenome, group2)

## B
b_plot <- b_peaks %>% 
          as.data.frame()%>%
          mutate(group = ifelse(Geneid %in% b_not_in_a$Geneid, "Not projected",
                            ifelse(Geneid %in% names(b_reciprocal), "Reciprocal overlap",
                                ifelse(Geneid %in% names(b_overlaps), "Projected with overlap",
                                    ifelse(Geneid %in% names(b_peaks_to_a), "Projected without overlap", NA)))),
                   group2 = ifelse(group == "Reciprocal overlap", "Projected with overlap", group))%>%
          dplyr::select(seqnames, Geneid, subgenome, group2)


df_proj <- rbind(a_plot, b_plot) %>%
              mutate(group2 = factor(group2, levels = c("Projected with overlap", 
                                                      "Projected without overlap","Not projected" )),
                     Geneid = str_replace(Geneid, "Interval", "Peak"))

df_plot <- df_proj %>%
            group_by(subgenome, group2) %>%
            summarise(N_peaks = dplyr::n())
                

df_proj <- df_proj %>%
mutate(flag = paste0(seqnames, subgenome, group2))

plot_colors <- c("#33A02C", "#1F78B4",   "#FF7F00")

# Save plot
pdf("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/plots/barplot_projections_permisive_v2.pdf", height = 3, width = 5)
df_plot %>%
  group_by(subgenome) %>%
  mutate(perc = N_peaks / sum(N_peaks) * 100) %>%
  ungroup() %>%
  ggplot(aes(x = subgenome, y = N_peaks, fill = group2)) + 
  geom_bar(stat = "identity") +
  geom_text(aes(label = paste0(N_peaks, "\n(", round(perc, 1), "%)")),
            size = 3, position = position_stack(vjust = 0.5)) +
  scale_y_continuous(labels = scales::comma) +
  scale_fill_manual(values = plot_colors) +
  theme_minimal() +
  labs(
    x = "Subgenomes", 
    y = "Number of Peaks", 
    fill = "Homology group"
  )

dev.off()

# Fisher test to check overlapping vs non-overlapping

fisher_data <- table(df_proj$subgenome, df_proj$group2)[, 1:2]
fisher.test(fisher_data)

