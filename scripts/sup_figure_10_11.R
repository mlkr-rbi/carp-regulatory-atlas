#######################################################################################
#                   Supplementary Figures 10 & 11 - volcano plots                     #
#######################################################################################
# Per-stage enhancer and TSS differential-accessibility volcano plots, coloured
# by PADRE homology category. One PDF per stage per feature type.
#
# Inputs:
#   - params$inputs$res_all_enh_rdata   (edgeR results, all stages, enhancers)
#   - params$inputs$res_all_tss_rdata   (edgeR results, all stages, TSSs)
#   - params$inputs$gr_homology_rds     (PADRE homology classification)
#
# Outputs:
#   - results/figures/sup_figure_10_11_volcano_enhancers_<stage>.pdf  (x6)
#   - results/figures/sup_figure_10_11_volcano_tss_<stage>.pdf        (x6)
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(edgeR)
  library(EnhancedVolcano)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()
set.seed(params$params$random_seed)

STAGE_LABELS <- c("Dome", "Early somitogenesis", "Late somitogenesis",
                  "Mid somitogenesis", "Prehatch", "Shield")

relabel_homology <- function(homology) {
  dplyr::case_when(
    homology %in% c("Reciprocal overlap",
                    "Projected with overlap")  ~ "Homeologous PADREs",
    homology == "Projected without overlap"    ~ "Homeologous regions",
    homology == "Not projected"                ~ "Singleton PADREs",
    TRUE ~ NA_character_
  )
}

# --- Inputs ------------------------------------------------------------------
env_enh <- new.env()
load(resolve_input(params$inputs$res_all_enh_rdata), envir = env_enh)
res_all_enh <- env_enh$res_all_enh

env_tss <- new.env()
load(resolve_input(params$inputs$res_all_tss_rdata), envir = env_tss)
res_all_tss <- env_tss$res_all_tss

gr_homology <- readRDS(resolve_input(params$inputs$gr_homology_rds))
homo_df <- gr_homology %>%
  as.data.frame() %>%
  select(Geneid, homology) %>%
  mutate(homology = relabel_homology(homology))

# --- Volcano plotter ---------------------------------------------------------
make_volcano <- function(results, stage_name, subtitle) {
  key_colour <- ifelse(results$homology == "Homeologous PADREs",  "#33A02C",
                ifelse(results$homology == "Homeologous regions", "#1F78B4",
                       "black"))
  key_colour[is.na(key_colour)] <- "grey"
  names(key_colour)[key_colour == "#33A02C"] <- "Homeologous PADREs"
  names(key_colour)[key_colour == "#1F78B4"] <- "Homeologous regions"

  EnhancedVolcano(results,
                  lab = rep("", nrow(results)),
                  x = "logFC", y = "FDR",
                  FCcutoff = params$params$lfc_threshold * 2,
                  pCutoffCol = "FDR",
                  pCutoff = params$params$fdr_threshold,
                  pointSize = 0.5,
                  colCustom = key_colour,
                  labSize = 3,
                  title = stage_name,
                  subtitle = subtitle,
                  gridlines.major = FALSE,
                  gridlines.minor = FALSE)
}

render_all <- function(res_list, feature_tag, subtitle) {
  names(res_list) <- STAGE_LABELS
  for (stage_name in STAGE_LABELS) {
    df <- res_list[[stage_name]] %>%
      as.data.frame() %>%
      mutate(Geneid = rownames(.)) %>%
      left_join(homo_df, by = "Geneid")
    out <- figure_path(sprintf(
      "sup_figure_10_11_volcano_%s_%s.pdf",
      feature_tag,
      str_replace_all(stage_name, " ", "_")))
    pdf(out, height = 7, width = 7)
    print(make_volcano(df, stage_name, subtitle))
    dev.off()
  }
}

render_all(res_all_enh, "enhancers", "Enhancers")
render_all(res_all_tss, "tss",       "TSSs")

print_session_info()
