#######################################################################################
#                   Carp-to-zebrafish PADRE projections                                #
#######################################################################################
# Projects PADREs from each carp subgenome to the zebrafish genome using the
# stitched liftOver chain, filters to peaks that landed on the expected homeolog
# chromosome, and classifies each peak by whether its projection overlaps a
# zebrafish cPADRE.
#
# Outputs (cached for figure scripts):
#   - data/_cache/peaks_homology.rds   (all-stage homology used by figure_5.R)
#   - data/_cache/a_to_zf.rds, b_to_zf.rds (full unstranded projections)
# Tables:
#   - results/tables/aPeaksToZf.bed, bPeaksToZf.bed
#
# Ported from Projections/carpToZfProj_v2.r (primary pipeline) with the
# per-stage loop from Projections/Carp2ZfProjectionsEveryStage.r folded in only
# for the homology classification (single peaks_homology object, not per-stage
# files — those aren't referenced downstream). Exploratory blocks at the end of
# carpToZfProj_v2.r (lines 480-556) that recompute the homology barplot with a
# stale variable set are dropped.
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(plyranges)
  library(rtracklayer)
  library(GenomicRanges)
  library(readxl)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()
set.seed(params$params$random_seed)

STATES <- params$params$chromhmm_states
state_order_priority <- c(10, 9, 8, 3, 2, 1, 7, 6, 4, 5)
state_index_to_name  <- setNames(STATES, as.character(seq_along(STATES)))

# --- Subgenome map -----------------------------------------------------------
sub_genomes <- read_xlsx(resolve_input(params$inputs$subgenome_xlsx))

determine_subgenome <- function(seqnames) {
  out <- rep(NA_character_, length(seqnames))
  out[seqnames %in% sub_genomes$A_ensembl_id] <- "A"
  out[seqnames %in% sub_genomes$B_ensembl_ID] <- "B"
  out
}

# --- PADREs at Dome stage (used for the primary carp-to-zf projection) ------
chromhmm_paths <- resolve_inputs(params$inputs$chromhmm_dense_bb)
chromhmm_segs <- lapply(chromhmm_paths, import)
names(chromhmm_segs) <- paste0(names(chromhmm_segs), "_10")
chromhmm_segs <- lapply(chromhmm_segs, function(segs) {
  segs$name <- as.vector(state_index_to_name[as.character(segs$name)])
  segs
})

atac_expression <- read_tsv(resolve_input(params$inputs$consensus_peak_counts),
                            comment = "#", show_col_types = FALSE) %>%
  mutate(subgenome = determine_subgenome(Chr))
peaks <- makeGRangesFromDataFrame(atac_expression, keep.extra.columns = TRUE)

assign_state_labels <- function(peaks_gr, stage_segs) {
  state_list <- split(stage_segs, stage_segs$name)
  state_list <- state_list[intersect(STATES[state_order_priority],
                                     names(state_list))]
  labels <- character(length(peaks_gr))
  for (state_name in names(state_list)) {
    hit <- overlapsAny(peaks_gr, state_list[[state_name]])
    labels[hit] <- state_name
  }
  tmp <- peaks_gr
  tmp$name <- labels
  tmp
}

padres_dome <- assign_state_labels(peaks, chromhmm_segs[[1]])
a_peaks <- padres_dome[which(padres_dome$subgenome == "A")]
b_peaks <- padres_dome[which(padres_dome$subgenome == "B")]

strand(a_peaks) <- "*"
strand(b_peaks) <- "*"

# --- LiftOver carp -> zebrafish ---------------------------------------------
zf_chain <- import.chain(resolve_input(params$inputs$liftover_carp_to_zf))

project_to_zf <- function(src_peaks, chain) {
  lifted <- liftOver(src_peaks, chain)
  names(lifted) <- src_peaks$Geneid
  lifted <- reduce(lifted, min.gapwidth = 300)
  unlist(lifted[elementNROWS(lifted) == 1])
}

homeolog_filter <- function(projected, src_peaks, zf_chr_map) {
  target_chr <- zf_chr_map[as.character(seqnames(projected))]
  src_geneids <- split(mcols(src_peaks)$Geneid,
                       as.character(seqnames(src_peaks)))
  ok <- mapply(function(chr, gid) {
    if (is.na(chr) || is.na(gid)) return(FALSE)
    gid %in% src_geneids[[chr]]
  }, chr = target_chr, gid = names(projected))
  projected$chr_check <- ok
  projected[!is.na(ok) & ok]
}

a_to_zf <- project_to_zf(a_peaks, zf_chain)
b_to_zf <- project_to_zf(b_peaks, zf_chain)

zf2a_chr <- setNames(sub_genomes$A_ensembl_id, sub_genomes$danio_chr)
zf2b_chr <- setNames(sub_genomes$B_ensembl_ID, sub_genomes$danio_chr)

a_to_zf <- homeolog_filter(a_to_zf, a_peaks, zf2a_chr)
b_to_zf <- homeolog_filter(b_to_zf, b_peaks, zf2b_chr)

saveRDS(a_to_zf, file.path(.cache_dir(), "a_to_zf.rds"))
saveRDS(b_to_zf, file.path(.cache_dir(), "b_to_zf.rds"))

export(a_to_zf, table_path("aPeaksToZf.bed"), format = "BED")
export(b_to_zf, table_path("bPeaksToZf.bed"), format = "BED")

# --- Overlap with zebrafish consensus PADREs --------------------------------
zf_cPADREs <- import(resolve_input(params$inputs$zf_prim5_cpadres_bed))
sl <- seqlevels(zf_cPADREs)
sl <- gsub(".*_", "", sl)
sl <- gsub("chr",  "", sl)
sl <- gsub("v",    ".", sl)
seqlevels(zf_cPADREs) <- sl

a_overlaps <- subsetByOverlaps(a_to_zf, zf_cPADREs)
b_overlaps <- subsetByOverlaps(b_to_zf, zf_cPADREs)

# --- Reciprocal A<->B<->Zf overlaps -----------------------------------------
common_peaks_env <- new.env()
load(file.path(.cache_dir(), "common_peaks_id.RData"), envir = common_peaks_env)
common_peaks_id <- common_peaks_env$common_peaks_id

a_common <- subsetByOverlaps(a_overlaps, b_overlaps) %>%
  mutate(reciprocal = names(.) %in% common_peaks_id$a_peak_id) %>%
  filter(reciprocal)

b_common <- subsetByOverlaps(b_overlaps, a_overlaps) %>%
  mutate(reciprocal = names(.) %in% common_peaks_id$b_peak_id) %>%
  filter(reciprocal)

# --- Projections that don't have triple overlap -----------------------------
otherProj_a <- a_to_zf[!(names(a_to_zf) %in% names(a_common))]
otherProj_b <- b_to_zf[!(names(b_to_zf) %in% names(b_common))]

a_overlap_zf    <- subsetByOverlaps(otherProj_a, zf_cPADREs)
a_nonOverlap_zf <- otherProj_a[!(names(otherProj_a) %in% names(a_overlap_zf))]

b_overlap_zf    <- subsetByOverlaps(otherProj_b, zf_cPADREs)
b_nonOverlap_zf <- otherProj_b[!(names(otherProj_b) %in% names(b_overlap_zf))]

# Cross-cut by whether the peak is also projected to the other subgenome
a_to_b <- import(table_path("aPeaksToB.bed"))
b_to_a <- import(table_path("bPeaksToA.bed"))

a_overlap_zf_projB    <- a_overlap_zf[names(a_overlap_zf) %in% a_to_b$name]
a_overlap_zf_NotProjB <- a_overlap_zf[!(names(a_overlap_zf) %in% a_to_b$name)]
b_overlap_zf_projA    <- b_overlap_zf[names(b_overlap_zf) %in% b_to_a$name]
b_overlap_zf_NotProjA <- b_overlap_zf[!(names(b_overlap_zf) %in% b_to_a$name)]

a_nonProjZf <- a_peaks[!(a_peaks$Geneid %in% names(a_to_zf))]
b_nonProjZf <- b_peaks[!(b_peaks$Geneid %in% names(b_to_zf))]

a_nonProjZf_projB    <- a_nonProjZf[a_nonProjZf$Geneid %in% a_to_b$name]
a_nonProjZf_NotProjB <- a_nonProjZf[!(a_nonProjZf$Geneid %in% a_to_b$name)]
b_nonProjZf_projA    <- b_nonProjZf[b_nonProjZf$Geneid %in% b_to_a$name]
b_nonProjZf_NotProjA <- b_nonProjZf[!(b_nonProjZf$Geneid %in% b_to_a$name)]

# --- Homology classification -------------------------------------------------
classify_a <- function(gr) {
  gr %>%
    dplyr::select(Geneid, Length) %>%
    mutate(subgenome = "A",
           zf_homology = case_when(
             Geneid %in% a_nonProjZf_NotProjB$Geneid    ~ "NotProjZf_NotProjB",
             Geneid %in% a_nonProjZf_projB$Geneid       ~ "NotProjZf_ProjB",
             Geneid %in% names(a_overlap_zf_NotProjB)   ~ "OverlapZf_NotProjB",
             Geneid %in% names(a_overlap_zf_projB)      ~ "OverlapZf_ProjB",
             Geneid %in% names(a_common)                ~ "OverlapZf_OverlapB",
             Geneid %in% names(a_nonOverlap_zf)         ~ "ProjZf_NotOverlapZf",
             TRUE                                       ~ NA_character_),
           zf_homo_simplified = case_when(
             zf_homology == "OverlapZf_OverlapB"                          ~ "OverlapCarpZf",
             zf_homology %in% c("OverlapZf_ProjB", "OverlapZf_NotProjB")  ~ "OverlapZf",
             zf_homology == "ProjZf_NotOverlapZf"                         ~ "ProjectedZf",
             zf_homology %in% c("NotProjZf_NotProjB", "NotProjZf_ProjB")  ~ "NotProjectedZf",
             TRUE                                                         ~ NA_character_))
}

classify_b <- function(gr) {
  gr %>%
    dplyr::select(Geneid, Length) %>%
    mutate(subgenome = "B",
           zf_homology = case_when(
             Geneid %in% b_nonProjZf_NotProjA$Geneid    ~ "NotProjZf_NotProjA",
             Geneid %in% b_nonProjZf_projA$Geneid       ~ "NotProjZf_ProjA",
             Geneid %in% names(b_overlap_zf_NotProjA)   ~ "OverlapZf_NotProjA",
             Geneid %in% names(b_overlap_zf_projA)      ~ "OverlapZf_ProjA",
             Geneid %in% names(b_common)                ~ "OverlapZf_OverlapA",
             Geneid %in% names(b_nonOverlap_zf)         ~ "ProjZf_NotOverlapZf",
             TRUE                                       ~ NA_character_),
           zf_homo_simplified = case_when(
             zf_homology == "OverlapZf_OverlapA"                          ~ "OverlapCarpZf",
             zf_homology %in% c("OverlapZf_ProjA", "OverlapZf_NotProjA")  ~ "OverlapZf",
             zf_homology == "ProjZf_NotOverlapZf"                         ~ "ProjectedZf",
             zf_homology %in% c("NotProjZf_NotProjA", "NotProjZf_ProjA")  ~ "NotProjectedZf",
             TRUE                                                         ~ NA_character_))
}

peaks_homology <- c(classify_a(a_peaks), classify_b(b_peaks))
saveRDS(peaks_homology, file.path(.cache_dir(), "peaks_homology.rds"))

# --- Overall carp-to-zf homology barplot ------------------------------------
nA <- sum(peaks_homology$subgenome == "A")
nB <- sum(peaks_homology$subgenome == "B")

plot_df <- as.data.frame(peaks_homology) %>%
  mutate(N_subgenome = dplyr::case_when(subgenome == "A" ~ nA,
                                         subgenome == "B" ~ nB)) %>%
  group_by(subgenome, N_subgenome, zf_homo_simplified) %>%
  summarise(N = dplyr::n(), .groups = "drop") %>%
  mutate(Freq = paste0(round(N / N_subgenome * 100, 1), "%"))

paper_colors <- c("#FF7F00", "#33A02C", "#6A3D9A", "#1F78B4")

pdf(figure_path("projections_carp_zf_barplot.pdf"), height = 4, width = 5)
print(
  ggplot(plot_df, aes(x = subgenome, y = N, fill = zf_homo_simplified)) +
    geom_bar(position = "stack", stat = "identity", alpha = 0.8) +
    theme_bw() +
    labs(x = NULL, y = "Number of peaks", fill = "Homology group",
         title = "Projections Carp to Zebrafish") +
    geom_text(aes(label = Freq), position = position_stack(vjust = 0.5),
              size = 3) +
    scale_y_continuous(labels = ~ format(.x, scientific = FALSE)) +
    scale_fill_manual(values = paper_colors)
)
dev.off()

print_session_info()
