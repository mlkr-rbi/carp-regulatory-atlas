#######################################################################################
#                 Tabulate carp-to-zebrafish orthologous coordinates                   #
#######################################################################################
# Joins the carp-to-zf projection coordinates with the homology-tagged PADRE
# GRanges, the per-stage ChromHMM calls, and the per-stage zebrafish cPADRE
# tracks to produce a single table of carp PADRE coordinates paired with their
# orthologous zebrafish peaks.
#
# Input: data/_cache/{peaks_homology.rds, a_to_zf.rds, b_to_zf.rds,
#                     padres_classes.RData} plus per-stage zf cPADRE beds.
# Output: results/tables/orthologous_coordinates_allStages.csv
#
# Ported from FiguresTablesAlba/orthologousCoordinates.r.
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(GenomicRanges)
  library(rtracklayer)
  library(data.table)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()
set.seed(params$params$random_seed)

# --- Inputs ------------------------------------------------------------------
peaks_homology_path <- file.path(.cache_dir(), "peaks_homology.rds")
if (!file.exists(peaks_homology_path)) {
  peaks_homology_path <- resolve_input(params$inputs$peaks_homology_rds)
}
peaks_homology <- readRDS(peaks_homology_path)

a_zf_path <- file.path(.cache_dir(), "a_to_zf.rds")
b_zf_path <- file.path(.cache_dir(), "b_to_zf.rds")
if (!file.exists(a_zf_path) || !file.exists(b_zf_path)) {
  stop("Run preprocessing/projections_carp_to_zf.R before this script.")
}
a_to_zf <- readRDS(a_zf_path)
b_to_zf <- readRDS(b_zf_path)

padres_path <- file.path(.cache_dir(), "padres_classes.RData")
if (!file.exists(padres_path)) {
  padres_path <- resolve_input(params$inputs$padres_classes_rdata)
}
env_padres <- new.env()
load(padres_path, envir = env_padres)
padres <- env_padres$padres

# --- Relabel zf homology to manuscript categories ---------------------------
homology_levels <- c("Orthologous and homeologous PADREs",
                     "Orthologous PADREs",
                     "Orthologous regions",
                     "Non-orthologous PADREs")

peaks_homology2 <- peaks_homology %>%
  as.data.frame() %>%
  mutate(homology = dplyr::case_when(
           zf_homo_simplified == "NotProjectedZf" ~ "Non-orthologous PADREs",
           zf_homo_simplified == "OverlapCarpZf"  ~ "Orthologous and homeologous PADREs",
           zf_homo_simplified == "OverlapZf"      ~ "Orthologous PADREs",
           zf_homo_simplified == "ProjectedZf"    ~ "Orthologous regions",
           TRUE                                   ~ NA_character_),
         homology = factor(homology, levels = homology_levels)) %>%
  dplyr::select(Geneid, seqnames:strand, subgenome, homology)

# --- Projection-coordinate data frames --------------------------------------
projection_df <- function(gr) {
  as.data.frame(gr) %>%
    mutate(Geneid = row.names(.)) %>%
    dplyr::rename(homolog_seqnames = seqnames,
                  homolog_start    = start,
                  homolog_end      = end,
                  homolog_width    = width,
                  homolog_strand   = strand) %>%
    dplyr::select(Geneid, homolog_seqnames, homolog_start, homolog_end,
                  homolog_width, homolog_strand)
}

a_df <- projection_df(a_to_zf)
b_df <- projection_df(b_to_zf)

# --- Match to zebrafish cPADREs ---------------------------------------------
fix_zf_seqlevels <- function(gr) {
  sl <- seqlevels(gr)
  sl <- gsub(".*_", "", sl)
  sl <- gsub("chr",  "", sl)
  sl <- gsub("v",    ".", sl)
  seqlevels(gr) <- sl
  gr
}

zf_cPADREs <- fix_zf_seqlevels(
  import(resolve_input(params$inputs$zf_prim5_cpadres_bed)))
mcols(zf_cPADREs)$Geneid <- as.character(seq_along(zf_cPADREs))

match_ortholog <- function(proj_df, zf_peaks) {
  gr <- GRanges(proj_df)
  names(gr) <- proj_df$Geneid
  hits <- findOverlaps(zf_peaks, gr)
  data.frame(
    Geneid           = names(gr)[subjectHits(hits)],
    orthologous_peak = mcols(zf_peaks)$Geneid[queryHits(hits)])
}

a_df <- a_df %>% left_join(match_ortholog(a_df, zf_cPADREs), by = "Geneid")
b_df <- b_df %>% left_join(match_ortholog(b_df, zf_cPADREs), by = "Geneid")

projected_peaks <- bind_rows(a_df, b_df)

orthologous_coordinates <- peaks_homology2 %>%
  left_join(projected_peaks, by = "Geneid")

# --- Per-stage PADRE labels (carp side) -------------------------------------
names(padres) <- c("01_Late_blastula", "03_Early_segmentation",
                   "05_Late_segmentation", "04_Mid_segmentation",
                   "06_Prehatching", "02_Gastrula")

padres_df <- rbindlist(lapply(names(padres), function(stg) {
  gr <- padres[[stg]]
  mcols(gr) <- mcols(gr)[, c("Geneid", "name"), drop = FALSE]
  mcols(gr)$stage <- stg
  as.data.frame(gr)
}))

padres_names <- padres_df %>%
  dplyr::select(Geneid, name, stage) %>%
  filter(Geneid %in% orthologous_coordinates$Geneid) %>%
  as.data.frame()

orthologous_coordinates_allStages <- orthologous_coordinates %>%
  left_join(padres_names, by = "Geneid") %>%
  dplyr::rename(PADRE = name)

# --- Per-stage zebrafish cPADRE state labels --------------------------------
zf_stage_files <- list(
  `01_Late_blastula`      = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/dome_cPADREs.bed",
  `03_Early_segmentation` = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/Hpf12_cPADREs.bed",
  `05_Late_segmentation`  = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/prim5_cPADREs.bed",
  `06_Prehatching`        = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/longPec_cPADREs.bed",
  `02_Gastrula`           = "http://data.genereg.net/damir/DANIO-CODE_annotations/danRer11_annotations/Epi75_cPADREs.bed")

allZf_cPADREs <- lapply(zf_stage_files, function(url) import(resolve_input(url)))

orth_padres_df <- rbindlist(lapply(names(allZf_cPADREs), function(stg) {
  gr <- fix_zf_seqlevels(allZf_cPADREs[[stg]])
  mcols(gr)$orthologous_peak  <- as.character(seq_along(gr))
  mcols(gr)$orthologous_PADRE <- mcols(gr)$name
  mcols(gr)$stage <- stg
  as.data.frame(gr)[, c("orthologous_peak", "stage", "orthologous_PADRE")]
}))

orthologous_coordinates_allStages2 <- orthologous_coordinates_allStages %>%
  left_join(orth_padres_df, by = c("orthologous_peak", "stage")) %>%
  dplyr::select(Geneid:homology, stage, PADRE, orthologous_peak,
                homolog_seqnames:homolog_strand, orthologous_PADRE) %>%
  dplyr::rename(orthology           = homology,
                orthologous_seqnames = homolog_seqnames,
                orthologous_start    = homolog_start,
                orthologous_end      = homolog_end,
                orthologous_width    = homolog_width,
                orthologous_strand   = homolog_strand)

write.csv(orthologous_coordinates_allStages2,
          table_path("orthologous_coordinates_allStages.csv"),
          row.names = FALSE)

print_session_info()
