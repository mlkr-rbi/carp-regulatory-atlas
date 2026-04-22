#######################################################################################
#           Tabulate homeologous PADRE coordinates across carp subgenomes              #
#######################################################################################
# Joins the carp-to-carp projection table with the per-PADRE homology labels and
# the per-stage ChromHMM calls to produce a single table of PADRE coordinates
# paired with the coordinates of their homeologous counterpart in the other
# subgenome, tagged with the active ChromHMM state at each developmental stage.
#
# Input: data/_cache/{GR_homology.rds, a_peaks_to_b.rds, b_peaks_to_a.rds,
#                     padres_classes.RData}
# Output: results/tables/homeologous_coordinates_allStages.csv
#
# Ported from FiguresTablesAlba/homologousCoordinates.r.
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(GenomicRanges)
  library(data.table)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()
set.seed(params$params$random_seed)

# --- Inputs: prefer cached outputs from projections_carp_to_carp.R -----------
gr_homology_path <- file.path(.cache_dir(), "GR_homology.rds")
if (!file.exists(gr_homology_path)) {
  gr_homology_path <- resolve_input(params$inputs$gr_homology_rds)
}
GR_homology <- readRDS(gr_homology_path)

a_to_b_path <- file.path(.cache_dir(), "a_peaks_to_b.rds")
b_to_a_path <- file.path(.cache_dir(), "b_peaks_to_a.rds")
if (!file.exists(a_to_b_path) || !file.exists(b_to_a_path)) {
  stop("Run preprocessing/projections_carp_to_carp.R before this script.")
}
a_peaks_to_b <- readRDS(a_to_b_path)
b_peaks_to_a <- readRDS(b_to_a_path)

padres_path <- file.path(.cache_dir(), "padres_classes.RData")
if (!file.exists(padres_path)) {
  padres_path <- resolve_input(params$inputs$padres_classes_rdata)
}
env_padres <- new.env()
load(padres_path, envir = env_padres)
padres <- env_padres$padres

# --- Relabel homology into manuscript categories -----------------------------
GR_PADREs <- GR_homology %>%
  as.data.frame() %>%
  dplyr::select(-any_of("name")) %>%
  mutate(homology = dplyr::case_when(
           homology == "Not projected"             ~ "Singleton PADREs",
           homology %in% c("Projected with overlap",
                           "Reciprocal overlap")   ~ "Homeologous PADREs",
           homology == "Projected without overlap" ~ "Homeologous regions",
           TRUE                                    ~ NA_character_)) %>%
  dplyr::select(Geneid, seqnames:strand, subgenome, homology)

# --- Projection-coordinate data frames (homolog_* columns) -------------------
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

a_df <- projection_df(a_peaks_to_b)
b_df <- projection_df(b_peaks_to_a)

# --- Find the matching homeologous peak id for each projection --------------
a_peaks <- padres[[1]][which(padres[[1]]$subgenome == "A")]
b_peaks <- padres[[1]][which(padres[[1]]$subgenome == "B")]
strand(a_peaks) <- "*"
strand(b_peaks) <- "*"

match_homeolog <- function(src_peaks, projected) {
  hits <- findOverlaps(src_peaks, projected)
  data.frame(
    Geneid           = names(projected)[subjectHits(hits)],
    homeologous_peak = mcols(src_peaks)$Geneid[queryHits(hits)])
}

matches_a_to_b <- match_homeolog(b_peaks, a_peaks_to_b)
matches_b_to_a <- match_homeolog(a_peaks, b_peaks_to_a)

a_df <- a_df %>% left_join(matches_a_to_b, by = "Geneid")
b_df <- b_df %>% left_join(matches_b_to_a, by = "Geneid")

projected_peaks <- bind_rows(a_df, b_df)

homeologous_coordinates <- GR_PADREs %>%
  left_join(projected_peaks, by = "Geneid")

# --- Per-stage PADRE labels --------------------------------------------------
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
  filter(Geneid %in% homeologous_coordinates$Geneid)

homeo_padres <- padres_names %>%
  dplyr::rename(homeologous_peak  = Geneid,
                homeologous_PADRE = name)

homeologous_coordinates_allStages <- homeologous_coordinates %>%
  left_join(padres_names, by = "Geneid") %>%
  dplyr::rename(PADRE = name) %>%
  left_join(homeo_padres, by = c("homeologous_peak", "stage")) %>%
  dplyr::select(Geneid:homology, stage, PADRE, homeologous_peak,
                homolog_seqnames:homolog_strand, homeologous_PADRE) %>%
  dplyr::rename(homeology           = homology,
                homeologous_seqnames = homolog_seqnames,
                homeologous_start    = homolog_start,
                homeologous_end      = homolog_end,
                homeologous_width    = homolog_width,
                homeologous_strand   = homolog_strand)

write.csv(homeologous_coordinates_allStages,
          table_path("homeologous_coordinates_allStages.csv"),
          row.names = FALSE)

print_session_info()
