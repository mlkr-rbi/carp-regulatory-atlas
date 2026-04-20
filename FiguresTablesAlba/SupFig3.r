#######################################################################################
#                                 Supplementary Figure 3 plots                        #
#######################################################################################
# Version: 1
# Created: 17-Apr-2026
# Context: 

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

plot_path <- "/home/apardo/Ccarpio/damir_paper/panels_paper/SupFig3/plots/v1"

# GTF object
TxDb.Carp <- makeTxDbFromGFF(
  "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/Cyprinus_carpio_carpio.Cypcar_WagV4.0.113.gtf")

## ChroHMM segments
chromHMM_files <- list.files("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/carpChromHMM/Feb25_analysis_with_selected_bam_files/", 
                             pattern = "_dense\\.bed", full.names = TRUE)

chromHMM_segs <- lapply(chromHMM_files, import)
names(chromHMM_segs) <- sapply(chromHMM_segs, function(x) x@trackLine@name)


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
stage_names = c("EnhA", "OpenChr", "TssA1", "TssA2", "TssFlank2",
                "TssFlank1", "Bival", "PrC", "Quies", "EnhFlank")
names(stage_names) <- as.character(1:10)
padres <- lapply(padres, function(x){ # Takes again the GRanges object and assign the PADREs names based on the coordinates
  tmp <- peaks
  tmp$name <- as.vector(stage_names[x])
  tmp
})

## CAGE data
carpCAGEexp <- readRDS("/home/apardo/Ccarpio/cage_analysis_v2/preliminary_analysis/in_data/carpCAGEexp.rds")

cage_tag_clusters <- lapply(tagClustersGR(carpCAGEexp),
                   function(gr){
                     seqlevels(gr, pruning.mode = "coarse") <- seqlevels(BSgenome.Ccarpio.Ensembl.WagV4.0)
                     seqinfo(gr) <- seqinfo(BSgenome.Ccarpio.Ensembl.WagV4.0)
                     gr
                   }
                  )

names(cage_tag_clusters)
names(chromHMM_segs)
cage_tag_clusters <- cage_tag_clusters[c(3, 5, 7, 6, 8, 4)]
names(cage_tag_clusters) <- names(chromHMM_segs)

cage_cre <- mapply(subsetByOverlaps, padres, cage_tag_clusters)
lapply(cage_cre, function(stg){
    filtered <- stg %>%
    filter(str_detect(name, "TssA"))
    length(filtered)
})
names(cage_cre)

# Get a table with coordinates of padres overlapping CAGE TC
keep_cols <- c("Geneid", "name")

cage_cre_reduced <- lapply(cage_cre, function(gr) {
  mcols(gr) <- mcols(gr)[, keep_cols, drop = FALSE]
  gr
})

padres_CAGE_overlap <- data.table::rbindlist(lapply(names(cage_cre_reduced), function(stg) {
  gr <- cage_cre_reduced[[stg]]
  mcols(gr)$stage <- stg
  as.data.frame(gr)
}))

head(padres_CAGE_overlap)

write_csv(padres_CAGE_overlap, "/home/apardo/Ccarpio/damir_paper/panels_paper/SupFig3/tables/padres_CAGE_overlap.csv")


## Ensembl TSS comparison
pdf(file.path(plot_path, "EnsemblSupported.pdf"), height = 3, width = 5)
padres %>% lapply(function(x){
  x$transcript <- x %over% promoters(TxDb.Carp)
  x
}) %>% { mapply(function(x, y){
  x$cage <- x %over% y
  x
}, ., cage_tag_clusters) } %>% bind_ranges(.id = "stage") %>%
  mutate(Ensembl = if_else(transcript, "Supported", "Not supported"),
         cage = if_else(cage, "Supported", "Not supported")) %>%
  filter(str_detect(name, "TssA")) %>% as.data.frame %>%
  select(Ensembl, transcript, cage, stage) %>%
  mutate(stage = factor(str_remove(stage, "_10$"),
                        levels = c("Dome", "Shield", "Esomites", 
                                   "Msomites", "Lsomites", "PreHatch"))) %>%
  ggplot(aes(Ensembl, fill = cage)) + geom_bar(position = "stack") + 
  theme_classic() + 
  facet_grid(stage ~ .) + 
  theme(strip.text.y = element_text(angle = 0, hjust = 0),
      strip.background = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1))+
  labs(x = "Supported by Ensembl transcript", 
       y = "Number of Active TSS", fill = "Supported by CAGE") + 
  coord_flip() +
  scale_fill_manual(values = c("Supported" = "salmon", "Not supported" = "gray"))
dev.off()
