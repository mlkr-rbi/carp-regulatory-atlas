#######################################################################################
#                    Shared helpers for figure scripts                                #
#######################################################################################
# Every figure and preprocessing script sources this file. Keep it self-contained — do
# not introduce dependencies on other scripts/ files.

suppressPackageStartupMessages({
  library(here)
  library(yaml)
  library(tools)
})

.cache_dir <- function() {
  dir <- here::here("data", "_cache")
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  dir
}

.results_dir <- function(sub) {
  dir <- here::here("results", sub)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  dir
}

load_params <- function(path = here::here("params", "params.yaml")) {
  yaml::read_yaml(path)
}

# Dispatch: URL -> download into data/_cache and return cached path.
#           Local path -> resolve relative to repo root and return.
# Re-downloads are skipped if the cache file already exists unless `refresh = TRUE`.
resolve_input <- function(x, refresh = FALSE) {
  if (length(x) != 1 || !is.character(x) || is.na(x) || !nzchar(x)) {
    stop("resolve_input() expects a single non-empty character string; got: ",
         utils::capture.output(print(x)))
  }
  if (grepl("^(https?|ftp)://", x)) {
    fname <- basename(sub("\\?.*$", "", x))
    dest <- file.path(.cache_dir(), fname)
    if (!file.exists(dest) || refresh) {
      message("[resolve_input] downloading ", x, " -> ", dest)
      old_timeout <- getOption("timeout")
      options(timeout = max(old_timeout, 3600))
      on.exit(options(timeout = old_timeout), add = TRUE)
      utils::download.file(x, dest, mode = "wb", quiet = TRUE)
    }
    return(dest)
  }
  is_absolute <- grepl("^(/|[A-Za-z]:[\\\\/])", x)
  local <- if (is_absolute) x else here::here(x)
  if (!file.exists(local)) {
    stop("resolve_input(): local path not found: ", local)
  }
  local
}

# Many inputs are name-indexed lists in params.yaml (e.g. atac_bigwigs[Dome]).
# resolve_inputs() applies resolve_input() element-wise and preserves names.
resolve_inputs <- function(xs, refresh = FALSE) {
  out <- lapply(xs, resolve_input, refresh = refresh)
  if (!is.null(names(xs))) names(out) <- names(xs)
  out
}

figure_path <- function(name) file.path(.results_dir("figures"), name)
table_path  <- function(name) file.path(.results_dir("tables"),  name)

# Stage ordering + colour palette used across Figures 3–5.
STAGES <- c("Dome", "Shield", "Esomites", "Msomites", "Lsomites", "PreHatch")

# Alternative spellings encountered in the legacy scripts: "Early somitogenesis",
# "Mid somitogenesis", "Late somitogenesis", "Prehatch". canonicalise_stage()
# maps those onto the STAGES vector above.
canonicalise_stage <- function(x) {
  dplyr::case_when(
    x %in% c("Dome", "Late_blastula", "Late blastula") ~ "Dome",
    x %in% c("Shield", "Gastrula") ~ "Shield",
    x %in% c("Esomites", "EarlySom", "Early somitogenesis",
             "Early_segmentation") ~ "Esomites",
    x %in% c("Msomites", "MidSom", "Mid somitogenesis",
             "Mid_segmentation") ~ "Msomites",
    x %in% c("Lsomites", "LateSom", "Late somitogenesis",
             "Late_segmentation") ~ "Lsomites",
    x %in% c("PreHatch", "Prehatch", "Prehatching") ~ "PreHatch",
    TRUE ~ NA_character_
  )
}

stage_palette <- function() {
  c(Dome     = "#1F78B4",
    Shield   = "#33A02C",
    Esomites = "#FB9A99",
    Msomites = "#E31A1C",
    Lsomites = "#FDBF6F",
    PreHatch = "#6A3D9A")
}

# ChromHMM state labels in the 10-state model used in the paper, ordered the way
# they appear in the manuscript figures.
CHROMHMM_STATES <- c("EnhA", "OpenChr", "TssA1", "TssA2", "TssFlank2",
                     "TssFlank1", "Bival", "PrC", "Quies", "EnhFlank")

# Subgenome assignment. The xlsx has columns A_ensembl_id / B_ensembl_ID listing
# the chromosome (seqnames) ids that belong to each subgenome.
load_subgenome_map <- function(xlsx_path) {
  sub_genomes <- readxl::read_xlsx(xlsx_path)
  function(seqnames) {
    out <- rep(NA_character_, length(seqnames))
    out[seqnames %in% sub_genomes$A_ensembl_id] <- "A"
    out[seqnames %in% sub_genomes$B_ensembl_ID] <- "B"
    out
  }
}

winsorize <- function(x, p = 0.99) {
  q <- stats::quantile(x, p, na.rm = TRUE)
  x[x > q] <- q
  x
}

# Print session info to stderr so redirecting Rscript output keeps it out of
# plot PDFs when scripts stream to stdout by mistake.
print_session_info <- function() {
  message("\n--- sessionInfo() ---")
  message(paste(utils::capture.output(utils::sessionInfo()), collapse = "\n"))
}
