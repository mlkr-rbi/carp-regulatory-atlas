#######################################################################################
#                               IGV Screenshot Figure 5                               #
#######################################################################################
# Version: 1
# Created: 12-Nov-2025
# Context: Find a good loci to plot for Fig5 to compare subgenomes of carp and zf

library(GenomicRanges)
library(tidyverse)
library(rtracklayer)
library(BSgenome.Ccarpio.Ensembl.WagV4.0)
library(BSgenome)
library(txdbmaker)
library(Gviz)
library(GenomicFeatures)
#BiocManager::install("RMariaDB")
library(RMariaDB)


#load("/Users/amadrero/Backup_codes/Backup_codes/CCarpio/Fig5/IGV_Fig5.RData")

# plot.path
plot_path <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/plots"


# Load data
aZf <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/projectionsEveryStage/out_data/aPeaksToZf_Lsomites_10.rds")
bZf <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/projectionsEveryStage/out_data/bPeaksToZf_Lsomites_10.rds")
zf <- import("http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/prim5_cPADREs.bed")

# Fixing chromosomes names
seqlevels(zf) <- gsub( ".*_", "", seqlevels(zf))
seqlevels(zf) <- gsub( "chr", "", seqlevels(zf))
seqlevels(zf) <- gsub( "v", ".", seqlevels(zf)) 


# Let's try just to do it for SOX2 (Chr CAJNDQ010000044.1: 17,420,033-17,460,243)

# Load equivalent chromosomes
sub_genomes <- readxl::read_xlsx("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/CarpChromosomeSubgenomes.xlsx")

sub_genomes[sub_genomes$A_ensembl_id == "CAJNDQ010000044.1" | sub_genomes$B_ensembl_ID == "CAJNDQ010000044.1",] # So chr44 is from subgenome A
# The corresponding chromosomes are subgB--> 6, and zf--> 22


# Create TxDb object for carp
#TxDb.Carp.WagV4.0 <- makeTxDbFromGFF(
#  "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/Cyprinus_carpio_carpio.Cypcar_WagV4.0.113.gtf")

# If working without server connection
TxDb.Carp.WagV4.0_ensembl <- makeTxDbFromEnsembl(organism = "Cyprinus carpio carpio")

# Create TxDb object for zf
TxDb.zf <- makeTxDbFromGFF(
  "https://ftp.ensembl.org/pub/release-113/gtf/danio_rerio/Danio_rerio.GRCz11.113.gtf.gz"
)

# Find sox2 for each genome
# zf --> ENSDARG00000070913
zf_sox2 <- genes(TxDb.zf)[grep("ENSDARG00000070913", mcols(genes(TxDb.zf))$gene_id, ignore.case=TRUE)]
 # chr 22: 37,347,896-37,349,967
#strand(zf_sox2) <- "*"
zf_sox2

carpA_sox2 <- genes(TxDb.Carp.WagV4.0_ensembl)[grep("ENSCCRG00000081265", mcols(genes(TxDb.Carp.WagV4.0_ensembl))$gene_id, ignore.case=TRUE)]
carpA_sox2
#strand(carpA_sox2) <- "*"

carpB_sox2 <- genes(TxDb.Carp.WagV4.0_ensembl)[grep("ENSCCRG00000054914", mcols(genes(TxDb.Carp.WagV4.0_ensembl))$gene_id, ignore.case=TRUE)]
carpB_sox2
#strand(carpB_sox2) <- "*"

# Chain to project carp to zf
#zf_chain <- import.chain("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/assets/Carp.Zebrafish.stiched.liftOver")
#
## I will project carp to zf just to check if I got the rigth coordinates of the sox2 gene in zf
#a_to_zf <- liftOver(carpA_sox2, zf_chain) # SubgA PADREs projected to zebrafish genome
#b_to_zf <- liftOver(carpB_sox2, zf_chain) # SubgA PADREs projected to zebrafish genome
#min(start(a_to_zf)) # chr 22: 19,205,577-37,350,377
#max(end(a_to_zf))
#
#min(start(b_to_zf)) # chr 22: 13,010,683-43,059,997
#max(end(b_to_zf))
# The coordinates of sox2 on zf_sox2 are inside the range in a_to_zf and b_to_zf. So the lift is probably ok

width(zf_sox2)
width(carpA_sox2)
width(carpB_sox2)

# To visualize upstream and downstream regulatory elements
pad_carp <- 2000  # 2 kb
carpA_window <- resize(carpA_sox2, width(carpA_sox2) + 2*pad_carp, fix="center")
carpB_window <- resize(carpB_sox2, width(carpB_sox2) + 2*pad_carp, fix="center")

pad_zf_R <- 2000
pad_zf_L <- 27000 # Because the gene in zf it's much shorter
zf_window <- zf_sox2 %>%
  as.data.frame() %>%
  mutate(start = start - pad_zf_L,
         end = end + pad_zf_R) %>%
  GRanges()

width(carpA_window)
width(carpB_window)
width(zf_window)

# ATAC signals Mid somites
ATAC_zf <- import("https://danio-code-dcc.genereg.net/files/annotated_files/ATAC-seq/DCD007268BS/ATAC-seq_Skarmeta_Lab_0002AS.DCD003096SQ.danRer11.USERmickael.dong.R1.merged.filt.tn5.rpm.signal.bigwig")
ATAC_carp <- import("/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/Carp_ATAC_R1_bigwig/Mid_segmentation_R1.mLb.clN.bigWig")

# Prepare tracks (just for Mid Somites for now)
ATAC_path_zf <- "https://danio-code-dcc.genereg.net/files/annotated_files/ATAC-seq/DCD007268BS/ATAC-seq_Skarmeta_Lab_0002AS.DCD003096SQ.danRer11.USERmickael.dong.R1.merged.filt.tn5.rpm.signal.bigwig"
ATAC_path_carp <- "/home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/Carp_ATAC_R1_bigwig/Mid_segmentation_R1.mLb.clN.bigWig"

PADRES_zf <- import("http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/Hpf12_cPADREs.bed")
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/carpToZf/projectionsEveryStage/in_data/padres.RData")
PADRES_carp <- padres[["Msomites_10"]]

PADRES_a <- PADRES_carp %>%
        as.data.frame() %>%
        filter(subgenome == "A") %>%
        mutate(name = factor(name, levels = c("TssA1", "TssA2", "TssFlank1", "TssFlank2", "EnhA", "EnhFlank", "Bival", "OpenChr", "PrC", "Quies"))) %>%
        GRanges()

PADRES_b <- PADRES_carp %>%
        as.data.frame() %>%
        filter(subgenome == "B") %>%
        mutate(name = factor(name, levels = c("TssA1", "TssA2", "TssFlank1", "TssFlank2", "EnhA", "EnhFlank", "Bival", "OpenChr", "PrC", "Quies"))) %>%
        GRanges()

PADRES_zf <- PADRES_zf %>%
  as.data.frame() %>%
  mutate(name = sub(".*_", "", name),
         name = factor(name, levels=c("TssA1", "TssA2", "TssFlank1", "TssFlank2", "EnhA1", "EnhFlank", "EnhWk1", "Pois", "ReprPC", "Quies"))) %>%
         GRanges()
seqlevels(PADRES_zf) <- gsub( ".*_", "", seqlevels(PADRES_zf))
seqlevels(PADRES_zf) <- gsub( "chr", "", seqlevels(PADRES_zf))
seqlevels(PADRES_zf) <- gsub( "v", ".", seqlevels(PADRES_zf)) 

export(PADRES_a,"/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/data/PADRES_a.bed")
export(PADRES_b,"/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/data/PADRES_b.bed")
export(PADRES_zf,"/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/data/PADRES_zf.bed")


# ---- Function to create BED-based AnnotationTracks for ATAC  ----

#makeATACBedTrack <- function(path, chr, start, end, genome) {
#  chr <- as.character(chr) 
#  dat <- import(path, which = GRanges(chr, IRanges(start, end)))
#  strand(dat) <- "*"
#  print(max(dat$score))
#
#  DataTrack(
#    range = dat,
#    genome = genome,
#    name = "ATAC", 
#    background.title = "brown", fontcolor = "black", fill = "navy", col.histogram = "navy", type = "hist",
#  lwd = 0.5,              # thinner outline
#  cex = 0.6,              # smaller symbols
#  ylim = c(0, max(dat$score, na.rm=TRUE)),
#  h = 1,
#  v = 1
#  )
#}

# I will change the function so it can be used without connection to the server
makeATACBedTrack2 <- function(file, chr, start, end, genome) {
  chr <- as.character(chr) 
  dat <- file
  strand(dat) <- "*"
  dat <- dat %>% subsetByOverlaps(GRanges(chr, IRanges(start, end)))
  print(max(dat$score))

  DataTrack(
    range = dat,
    genome = genome,
    name = "ATAC", 
    background.title = "brown", fontcolor = "black", fill = "navy", col.histogram = "navy", type = "hist",
  lwd = 0.5,              # thinner outline
  cex = 0.6,              # smaller symbols
  ylim = c(0, max(dat$score, na.rm=TRUE)),
  h = 1,
  v = 1
  )
}

ATAC_zf
seqlevels(ATAC_zf) <- gsub( ".*_", "", seqlevels(ATAC_zf))
seqlevels(ATAC_zf) <- gsub( "chr", "", seqlevels(ATAC_zf))
seqlevels(ATAC_zf) <- gsub( "v", ".", seqlevels(ATAC_zf)) 

makeATACBedTrackZf <- function(file, chr, start, end, genome) {
  chr <- as.character(chr) 
  dat <- file
  strand(dat) <- "*"
  dat <- dat %>% subsetByOverlaps(GRanges(chr, IRanges(start, end)))
  
  print(max(dat$score))

  print(dat)
  print(unique(seqnames(dat)))
  
  DataTrack(
    range = dat,
    genome = genome,
    name = "ATAC", 
    background.title = "brown", fontcolor = "black", fill = "navy", col.histogram = "navy", type = "hist",
  lwd = 0.5,              # thinner outline
  cex = 0.6,              # smaller symbols
  ylim = c(0, max(dat$score, na.rm=TRUE)),
  h = 1,
  v = 1
  )
}


# Create ATAC bed tracks
options(ucscChromosomeNames=FALSE)
ATACbedTracks_zf <- makeATACBedTrackZf(file = ATAC_zf, chr = as.character(seqnames(zf_window)), start = start(zf_window), end = end(zf_window), genome = "Danio rerio")
ATACbedTracks_a <- makeATACBedTrack2(file = ATAC_carp, chr = as.character(seqnames(carpA_window)), start = start(carpA_window), end = end(carpA_window), genome = "Cyprinus carpio carpio")
ATACbedTracks_b <- makeATACBedTrack2(file = ATAC_carp, chr = seqnames(carpB_window), start = start(carpB_window), end = end(carpB_window), genome = "Cyprinus carpio carpio")



# ---- Function to create BED-based AnnotationTracks for PADREs  ----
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

# Assign colours per chromatin states
colors2 <- c(
  EnhA1      = "#E31A1C",  
  Pois   = "#FF7F00",  
  TssA1     = "#A6CEE3",  
  TssA2     = "#33A02C",  
  TssFlank1 = "#1F78B4",  
  TssFlank2 = "#B2DF8A",  
  EnhWk1     = "#6A3D9A",  
  ReprPC       = "#CAB2D6",  
  Quies     = "#A1A2A3",  
  EnhFlank  = "#FB9A99"
)

makeBedTrackCarp <- function(path, chr, start, end) {
  dat <- import(path, which = GRanges(chr, IRanges(start, end)))
  strand(dat) <- "*"
  
  # Assign colors based on the "name" field in the BED file
  dat$fill <- colors[as.character(dat$name)]
  
  AnnotationTrack(
    range = dat,
    genome = "Cyprinus carpio carpio",
    name = "", 
    chromosome = chr,
    stacking = "dense",
    fill = dat$fill,
    col = NA,
    height = 0.5
  )
}

makeBedTrackZf <- function(path, chr, start, end) {
  dat <- import(path, which = GRanges(chr, IRanges(start, end)))
  strand(dat) <- "*"
  
  # Assign colors based on the "name" field in the BED file
  dat$fill <- colors2[as.character(dat$name)]
  
  AnnotationTrack(
    range = dat,
    genome = "Danio rerio",
    name = "", 
    chromosome = chr,
    stacking = "dense",
    fill = dat$fill,
    col = NA,
    height = 0.5
  )
}
#PADRES_path_a <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/data/PADRES_a.bed"
#PADRES_path_b <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/data/PADRES_b.bed"
#PADRES_path_zf <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/data/PADRES_zf.bed"
# Path when working locally
#PADRES_path_a <- "/Users/amadrero/Backup_codes/Backup_codes/CCarpio/Fig5/PADRES_a.bed"
#PADRES_path_b <- "/Users/amadrero/Backup_codes/Backup_codes/CCarpio/Fig5/PADRES_b.bed"
#PADRES_path_zf <- "/Users/amadrero/Backup_codes/Backup_codes/CCarpio/Fig5/PADRES_zf.bed"
#PADRES_path_zf <- "PADRES_zf.bed"

# When wortker in the server
PADRES_path_a <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/data/PADRES_a.bed"
PADRES_path_b <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/data/PADRES_b.bed"
PADRES_path_zf <- "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/data/PADRES_zf.bed"


PADREbedTracks_a <- makeBedTrackCarp(path = PADRES_path_a, chr = seqnames(carpA_window), start = start(carpA_window), end = end(carpA_window))
PADREbedTracks_b <- makeBedTrackCarp(path = PADRES_path_b, chr = seqnames(carpB_window), start = start(carpB_window), end = end(carpB_window))
PADREbedTracks_zf <- makeBedTrackZf(path = PADRES_path_zf, chr = seqnames(zf_window), start = start(zf_window), end = end(zf_window))

# ---- Axis and Gene tracks ----
axisTrackA <- GenomeAxisTrack(
  name = "Chr CAJNDQ010000044.1:17418708-17450509",
  height = 0.5)
axisTrackB <- GenomeAxisTrack(
  name = "Chr CAJNDQ010000006.1:4046200-4076268",
  height = 0.5)
axisTrackZf <- GenomeAxisTrack(
  name = "Chr 22:37320896-37351967 ",
  height = 0.5)

genModA_full <- GeneRegionTrack(
  TxDb.Carp.WagV4.0_ensembl,
  chromosome = "CAJNDQ010000044.1",
  start = start(carpA_window),
  end = end(carpA_window),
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
genModA <- genModA_full[genModA_full@range@elementMetadata@listData$gene == "ENSCCRG00000081265"]

genModB_full <- GeneRegionTrack(
  TxDb.Carp.WagV4.0_ensembl,
  chromosome = "CAJNDQ010000006.1",
  start = start(carpB_window),
  end = end(carpB_window),
  strand = "+",
  gene_id = "ENSCCRG00000054914",
  gene = "ENSCCRG00000054914",
  name = "",
  showId = FALSE,                   # display "SOX2" label
  #geneSymbol = TRUE,
  transcriptAnnotation = "symbol",  # annotate transcripts
  stacking = "squish",     # avoid overlapping transcripts
  collapseTranscripts = "longest",
  col.line = "gray40"                   
)
str(genModB_full)
genModB <- genModB_full[genModB_full@range@elementMetadata@listData$gene == "ENSCCRG00000054914"]

genModZf_full <- GeneRegionTrack(
  TxDb.zf,
  chromosome = "22",
  start = start(zf_window),
  end = end(zf_window),
  strand = "-",
  gene_id = "ENSDART00000104493",
  name = "",
  showId = FALSE,                   # display "SOX2" label
  #geneSymbol = TRUE,
  transcriptAnnotation = "symbol",  # annotate transcripts
  stacking = "squish",     # avoid overlapping transcripts
  collapseTranscripts = "longest",
  col.line = "gray40"                   
)
genModZf <- genModZf_full[genModZf_full@range@elementMetadata@listData$gene == "ENSDARG00000070913" & genModZf_full@range@elementMetadata@listData$transcript == "ENSDART00000104493"]
genModZf <- genModZf_full[genModZf_full@range@elementMetadata@listData$transcript == "ENSDART00000104493"]
genModZf_full@range@elementMetadata@listData$gene[genModZf_full@range@elementMetadata@listData$transcript == "ENSDART00000104493"]

str(genModZf_full)
genModZf_full@range@elementMetadata@listData$transcript


all_tracks_a <- c(
  axisTrackA, genModA, PADREbedTracks_a, ATACbedTracks_a
)

all_tracks_b <- c(
  axisTrackB, genModB, PADREbedTracks_b, ATACbedTracks_b
)

all_tracks_zf <- c(
  axisTrackZf, genModZf, PADREbedTracks_zf, ATACbedTracks_zf
)

pdf(file.path(plot_path, "TracksA_v1.pdf"), height = 4.858, width = 4.858)
plotTracks(
  all_tracks_a,
  from = start(carpA_window),
  to = end(carpA_window),
  chromosome = as.character(seqnames(carpA_window))
  )
dev.off()

pdf(file.path(plot_path, "TracksB_v1.pdf"), height = 4.858, width = 4.858)
plotTracks(
  all_tracks_b,
  from = start(carpB_window),
  to = end(carpB_window),
  chromosome = as.character(seqnames(carpB_window))
)
dev.off()

pdf(file.path(plot_path, "TracksZf_v1.pdf"), height = 4.858, width = 4.858)
plotTracks(
  all_tracks_zf,
  from = start(zf_window),
  to = end(zf_window),
  chromosome = as.character(seqnames(zf_window))
)
dev.off()

#------------------------------------------------------
pdf(file.path(plot_path, "TracksA_v3.pdf"), height = 1.7, width = 6.858)
plotTracks(
  all_tracks_a,
  from = start(carpA_window),
  to = end(carpA_window),
  chromosome = as.character(seqnames(carpA_window)),
  sizes = c(0.1, 0.1, 0.05, 0.1),
  background.title = "white",
  col.title = "black",
  cex.title = 0.6,
  fontcolor.title = "black",
  cex.title = 0.5,
  cex.axis = 0.5,
  shape = "box",
  just.group = "above",
  col.axis = "black",
  #col.line = NA, 
  cex.feature = .5, just.feature = "above"
)
dev.off()

pdf(file.path(plot_path, "TracksB_v3.pdf"), height = 1.7, width = 6.858)
plotTracks(
  all_tracks_b,
  from = start(carpB_window),
  to = end(carpB_window),
  chromosome = as.character(seqnames(carpB_window)),

  sizes = c(0.1, 0.1, 0.05, 0.1),
  background.title = "white",
  col.title = "black",
  cex.title = 0.6,
  fontcolor.title = "black",
  cex.title = 0.5,
  cex.axis = 0.5,
  shape = "box",
  just.group = "above",
  col.axis = "black",
  #col.line = NA, 
  cex.feature = .5, just.feature = "above"
)
dev.off()

pdf(file.path(plot_path, "TracksZf_v3.pdf"), height = 1.7, width = 6.858)
plotTracks(
  all_tracks_zf,
  from = start(zf_window),
  to = end(zf_window),
  chromosome = as.character(seqnames(zf_window)),

  sizes = c(0.1, 0.1, 0.05, 0.1),
  background.title = "white",
  col.title = "black",
  cex.title = 0.6,
  fontcolor.title = "black",
  cex.title = 0.5,
  cex.axis = 0.5,
  shape = "box",
  just.group = "above",
  col.axis = "black",
  #col.line = NA, 
  cex.feature = .5, just.feature = "above"
)
dev.off()

save.image(file = "/home/apardo/Ccarpio/damir_paper/panels_paper/Figure5/data/IGV_Fig5.RData")
