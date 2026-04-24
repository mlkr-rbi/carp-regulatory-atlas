#######################################################################################
#                              Figure 5 - main panels                                 #
#######################################################################################
# Reproduces manuscript Figure 5: carp-to-zebrafish homology barplot (5B) and
# per-subgenome ATAC heatmaps at Mid somites (5C). Panel 5A is a hand-drawn
# schematic; panel 5D (SOX2 browser screenshot) is NOT rendered by R — the
# loci and recommended tracks are written to
# results/tables/figure_5d_browser_coordinates.tsv for manual loading into
# UCSC / IGV.
#
# Ported from FiguresTablesAlba/Figure5_v2.r (lines 1-594 only; lines 595-819
# in the source reference undefined `matrices_by_subgenome` / `l_peaks` from a
# missing `Fig5.RData` workspace and do not produce any published panel).
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(rtracklayer)
  library(genomation)
  library(GenomicRanges)
  library(RColorBrewer)
  library(ComplexHeatmap)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()
set.seed(params$params$random_seed)

STAGES    <- params$params$dev_stages
USE_CACHE <- isTRUE(params$params$use_cached_summary)

HOMOLOGY_LEVELS  <- c("Orthologous and homeologous PADREs",
                      "Orthologous PADREs",
                      "Orthologous regions",
                      "Non-orthologous PADREs")
HOMOLOGY_COLOURS <- c(`Orthologous and homeologous PADREs` = "#33A02C",
                      `Orthologous PADREs`                = "#1F78B4",
                      `Orthologous regions`               = "#FF7F00",
                      `Non-orthologous PADREs`            = "#6A3D9A")
SUBGENOME_COLOURS <- c(`A > B` = "#a18eb0", `B > A` = "#88b4aa")

relabel_zf_homology <- function(tag) {
  dplyr::case_when(
    tag == "NotProjectedZf" ~ "Non-orthologous PADREs",
    tag == "OverlapCarpZf"  ~ "Orthologous and homeologous PADREs",
    tag == "OverlapZf"      ~ "Orthologous PADREs",
    tag == "ProjectedZf"    ~ "Orthologous regions",
    TRUE ~ NA_character_
  )
}

# --- 5B: Carp-to-zebrafish homology barplot -----------------------------------

if (USE_CACHE) {
  bar_df <- read_tsv(resolve_input(params$inputs$cached_figure5b_bar_chart),
                     show_col_types = FALSE) %>%
    mutate(homology = factor(category, levels = HOMOLOGY_LEVELS))
  totals <- bar_df %>%
    group_by(subgenome) %>%
    summarise(N_subgenome = sum(count), .groups = "drop")
  homo_summary <- bar_df %>%
    inner_join(totals, by = "subgenome") %>%
    transmute(subgenome, homology, N = count,
              Freq = round(pct, 1))
  peaks_homology <- NULL
} else {
  peaks_homology <- readRDS(resolve_input(params$inputs$peaks_homology_rds))
  peaks_homology <- peaks_homology %>%
    as.data.frame() %>%
    mutate(homology = relabel_zf_homology(zf_homo_simplified),
           homology = factor(homology, levels = HOMOLOGY_LEVELS)) %>%
    GRanges()
  totals <- tibble(
    subgenome = c("A", "B"),
    N_subgenome = c(sum(peaks_homology$subgenome == "A"),
                    sum(peaks_homology$subgenome == "B"))
  )
  homo_summary <- peaks_homology %>%
    as.data.frame() %>%
    inner_join(totals, by = "subgenome") %>%
    group_by(subgenome, N_subgenome, homology) %>%
    summarise(N = dplyr::n(), .groups = "drop") %>%
    mutate(Freq = round(N / N_subgenome * 100, 1))
}

write_tsv(homo_summary, table_path("figure_5b_bar_chart.tsv"))

pdf(figure_path("figure_5b_barplot.pdf"), height = 8, width = 6)
print(
  homo_summary %>%
    ggplot(aes(subgenome, N, fill = homology)) +
    geom_bar(stat = "identity", position = "stack", width = 0.8) +
    geom_text(aes(label = paste0(N, "\n(", Freq, "%)")),
              size = 3, position = position_stack(vjust = 0.5)) +
    scale_y_continuous(labels = ~ format(.x, scientific = FALSE)) +
    scale_fill_manual(values = HOMOLOGY_COLOURS) +
    theme_classic() +
    theme(legend.position = "none") +
    labs(x = NULL, y = NULL)
)
dev.off()

# --- 5B (diff): B% - A% divergence barplot ------------------------------------

diff_data <- homo_summary %>%
  select(subgenome, homology, Freq) %>%
  pivot_wider(names_from = subgenome, values_from = Freq,
              names_prefix = "pct_") %>%
  mutate(diff = pct_B - pct_A,
         direction = ifelse(diff < 0, "A > B", "B > A"),
         label = ifelse(diff > 0,
                        paste0("+", round(diff, 1), " pp"),
                        paste0(round(diff, 1), " pp")),
         homology = factor(homology, levels = rev(HOMOLOGY_LEVELS)))
write_tsv(diff_data, table_path("figure_5b_difference.tsv"))

label_nudge <- ifelse(diff_data$diff < 0, -0.05, 0.05)
label_hjust <- ifelse(diff_data$diff < 0, 1, 0)

pdf(figure_path("figure_5b_difference.pdf"), height = 8, width = 8)
print(
  ggplot(diff_data, aes(diff, homology, fill = direction)) +
    geom_col(width = 0.6) +
    geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.4) +
    geom_text(aes(x = diff + label_nudge, label = label, hjust = label_hjust),
              size = 3.5) +
    scale_fill_manual(values = SUBGENOME_COLOURS) +
    scale_x_continuous(
      limits = c(-1, 1) * max(abs(diff_data$diff), na.rm = TRUE) * 1.4) +
    scale_y_discrete(labels = c(
      "Orthologous and homologous PADREs" = "Orthologous &\nhomologous PADREs",
      "Orthologous PADREs"                = "Orthologous PADREs",
      "Orthologous regions"               = "Orthologous regions",
      "Non-orthologous PADREs"            = "Non-orthologous PADREs")) +
    labs(x = "Difference (B% - A%)", y = NULL, fill = NULL) +
    theme_classic() +
    theme(#axis.text.y  = element_blank(),
          axis.title.x = element_text(size = 10),
          legend.position = "bottom",
          legend.key.size = unit(0.5, "cm"))
)
dev.off()

# --- 5C: per-subgenome ATAC heatmaps (Mid somites) ----------------------------
# The heatmap panels require the raw peaks_homology GRanges + bigWigs; skipped
# in cached-only mode because no summarised TSV substitute exists.

if (USE_CACHE && is.null(peaks_homology)) {
  message("[figure_5] use_cached_summary = true — skipping 5C heatmaps ",
          "(they require the raw peaks_homology.rds + ATAC bigWigs).")
} else {
  a_to_zf <- import(resolve_input(params$inputs$a_to_zf_bed))
  b_to_zf <- import(resolve_input(params$inputs$b_to_zf_bed))

  a_peaks <- read_tsv(resolve_input(params$inputs$a_all_fields_tsv),
                      show_col_types = FALSE) %>% GRanges()
  b_peaks <- read_tsv(resolve_input(params$inputs$b_all_fields_tsv),
                      show_col_types = FALSE) %>% GRanges()
  invisible(list(a_peaks, b_peaks))  # reference to keep import validated

  env5c <- new.env()
  load(resolve_input(params$inputs$padres_classes_rdata), envir = env5c)
  padres_cached <- env5c$padres

  tracks_zf <- import(resolve_input(params$inputs$zf_atac_mid_bigwig))
  # Strip lab prefixes from seqnames to match the liftover BEDs.
  sl <- seqlevels(tracks_zf)
  sl <- gsub(".*_", "", sl)
  sl <- gsub("chr", "", sl)
  sl <- gsub("v", ".", sl)
  seqlevels(tracks_zf) <- sl

  tracks_carp <- import(resolve_input(params$inputs$atac_bigwigs$Msomites))

  homology_groups <- peaks_homology %>%
    as.data.frame() %>%
    select(Geneid, homology)

  peak_mat <- padres_cached[["Msomites_10"]] %>%
    as.data.frame() %>%
    filter(name != "Quies") %>%
    inner_join(homology_groups, by = "Geneid") %>%
    GRanges()
  mcols(peak_mat) <- mcols(peak_mat)[, c("Geneid", "subgenome", "homology")]

  peak_mat_a <- peak_mat[peak_mat$subgenome == "A"]
  peak_mat_b <- peak_mat[peak_mat$subgenome == "B"]

  build_proj <- function(to_zf, peak_mat_sub) {
    to_zf %>%
      as.data.frame() %>%
      dplyr::rename(Geneid = name) %>%
      select(-score) %>%
      inner_join(homology_groups, by = "Geneid") %>%
      filter(Geneid %in% peak_mat_sub$Geneid) %>%
      GRanges()
  }

  add_specific <- function(proj_gr, peak_mat_sub) {
    carp_specific <- peak_mat_sub %>%
      as.data.frame() %>%
      select(-subgenome) %>%
      filter(homology == "Non-orthologous PADREs") %>%
      GRanges()
    c(proj_gr, carp_specific)
  }

  align_by_geneid <- function(peak_gr, proj_gr) {
    idx <- peak_gr$Geneid
    names(peak_gr) <- peak_gr$Geneid
    names(proj_gr) <- proj_gr$Geneid
    proj_gr[idx]
  }

  proj_a <- add_specific(build_proj(a_to_zf, peak_mat_a), peak_mat_a)
  proj_b <- add_specific(build_proj(b_to_zf, peak_mat_b), peak_mat_b)
  proj_a <- align_by_geneid(peak_mat_a, proj_a)
  proj_b <- align_by_geneid(peak_mat_b, proj_b)

  # Concatenate carp seqnames at score 0 into the zf target so both genome
  # coordinate systems can be scored by ScoreMatrixBin in one call.
  null_carp_track <- tracks_carp %>%
    as.data.frame() %>%
    mutate(score = 0) %>%
    GRanges()
  zf_plus_null <- c(tracks_zf, null_carp_track)

  make_score_matrix <- function(windows, target) {
    ScoreMatrixBin(windows    = as(resize(windows, 4000, fix = "center"),
                                   "GRanges"),
                   target     = target,
                   weight.col = "score",
                   bin.num    = 400,
                   strand.aware = TRUE)
  }

  matrix_a_peaks <- make_score_matrix(peak_mat_a, tracks_carp)
  matrix_a_proj  <- make_score_matrix(proj_a,     zf_plus_null)
  matrix_b_peaks <- make_score_matrix(peak_mat_b, tracks_carp)
  matrix_b_proj  <- make_score_matrix(proj_b,     zf_plus_null)

  matrices_a <- intersectScoreMatrixList(
    ScoreMatrixList(list(matrix_a_peaks, matrix_a_proj)))
  matrices_b <- intersectScoreMatrixList(
    ScoreMatrixList(list(matrix_b_peaks, matrix_b_proj)))
  names(matrices_a) <- c("A PADREs", "Zf orthologous")
  names(matrices_b) <- c("B PADREs", "Zf orthologous")

  group_by_homology <- function(mats, proj_gr) {
    grp <- proj_gr$homology[as.integer(rownames(mats[[2]]))]
    grp <- factor(grp, levels = HOMOLOGY_LEVELS)
    grp <- droplevels(grp)
    ord <- order(grp)
    list(mats = lapply(mats, function(m) m[ord, ]),
         group = grp[ord])
  }

  insert_separators <- function(mats, group) {
    idx_a <- which(group == "Orthologous and homeologous PADREs")
    idx_b <- which(group == "Orthologous PADREs")
    idx_c <- which(group == "Orthologous regions")
    idx_d <- which(group == "Non-orthologous PADREs")

    n_line <- max(5,   round(length(group) * 0.002))
    n_gap  <- max(200, round(length(group) * 0.05))
    ncol_m <- ncol(mats[[1]])
    sep_line <- matrix(NA_real_, nrow = n_line, ncol = ncol_m)
    sep_gap  <- matrix(NA_real_, nrow = n_gap,  ncol = ncol_m)

    mat_list <- lapply(mats, function(m) {
      mm <- as.matrix(m)
      new_mat <- rbind(mm[idx_a, ], sep_line,
                       mm[idx_b, ], sep_line,
                       mm[idx_c, ], sep_gap,
                       mm[idx_d, ])
      new("ScoreMatrix", new_mat)
    })
    names(mat_list) <- names(mats)
    class(mat_list) <- "ScoreMatrixList"

    new_group <- factor(
      c(rep("Orthologous and homeologous PADREs", length(idx_a)),
        rep("line1", n_line),
        rep("Orthologous PADREs",                length(idx_b)),
        rep("line2", n_line),
        rep("Orthologous regions",               length(idx_c)),
        rep("gap", n_gap),
        rep("Non-orthologous PADREs",            length(idx_d))),
      levels = c("Orthologous and homeologous PADREs", "line1",
                 "Orthologous PADREs", "line2",
                 "Orthologous regions", "gap",
                 "Non-orthologous PADREs"))

    list(mats = mat_list, group = new_group)
  }

  sep_colours <- c(HOMOLOGY_COLOURS,
                   line1 = "black", line2 = "black", gap = "white")[
    c("Orthologous and homeologous PADREs", "line1",
      "Orthologous PADREs", "line2",
      "Orthologous regions", "gap",
      "Non-orthologous PADREs")]

  plot_heatmap <- function(grouped, path) {
    sep <- insert_separators(grouped$mats, grouped$group)
    pdf(path, height = 3, width = 4)
    multiHeatMatrix(sep$mats, col = brewer.pal(9, "Blues"),
                    xcoords = c(-2000, 2000), group = sep$group,
                    order = FALSE, group.col = sep_colours,
                    cex.lab = .5, cex.axis = .5, cex.legend = .5,
                    winsorize = c(0, 99), common.scale = TRUE)
    dev.off()
  }

  plot_score_plot <- function(grouped, path) {
    mats  <- grouped$mats
    group <- grouped$group
    xs    <- seq(-2000, 2000, length.out = ncol(mats[[1]]))
    groups_lvl <- levels(group)
    pdf(path, height = 2.75, width = 6.463)
    par(mfrow = c(1, length(mats)), mar = c(4, 4, 2, 1))
    for (i in seq_along(mats)) {
      mat <- mats[[i]]
      plot(NULL, xlim = range(xs), ylim = c(0, 0.8),
           xlab = "Position relative to center", ylab = "Average signal",
           cex.lab = 0.7, main = names(mats)[i])
      for (g in seq_along(groups_lvl)) {
        avg <- colMeans(mat[group == groups_lvl[g], , drop = FALSE],
                        na.rm = TRUE)
        q99 <- quantile(avg, 0.99, na.rm = TRUE)
        avg[avg > q99] <- q99
        lines(xs, avg, col = HOMOLOGY_COLOURS[groups_lvl[g]], lwd = 1)
      }
      legend("topright", legend = groups_lvl,
             col = HOMOLOGY_COLOURS[groups_lvl],
             lty = 1, lwd = 1, cex = 0.5, bty = "n")
    }
    dev.off()
  }

  grp_a <- group_by_homology(matrices_a, proj_a)
  grp_b <- group_by_homology(matrices_b, proj_b)

  plot_heatmap(grp_a, figure_path("figure_5c_subgenomeA_heatmap.pdf"))
  plot_heatmap(grp_b, figure_path("figure_5c_subgenomeB_heatmap.pdf"))
  plot_score_plot(grp_a, figure_path("figure_5c_subgenomeA_scoreplot.pdf"))
  plot_score_plot(grp_b, figure_path("figure_5c_subgenomeB_scoreplot.pdf"))
}

# --- 5D: browser coordinates (Gviz replacement) ------------------------------- Needs to be updated with new screen shots
# Each row names one track to load for comparison. See the README for the
# full list of recommended public URLs; these are echoed into the TSV so the
# file is self-contained.

#browser_coords <- tibble::tribble(
#  ~panel,     ~genome,                                    ~chromosome,          ~start,      ~end,       ~gene,   ~transcript,              ~strand,
#  "Figure 5D","Cyprinus_carpio_carpio.Cypcar_WagV4.0 (A)","CAJNDQ010000044.1",  17418708L,   17450509L,   "SOX2",  "ENSCCRG00000081265",    "+",
#  "Figure 5D","Cyprinus_carpio_carpio.Cypcar_WagV4.0 (B)","CAJNDQ010000006.1",   4046200L,    4076268L,   "SOX2",  "ENSCCRG00000054914",    "+",
#  "Figure 5D","Danio_rerio.GRCz11",                        "22",                37320896L,   37351967L,   "sox2",  "ENSDART00000104493",    "+"
#)
#write_tsv(browser_coords, table_path("figure_5d_browser_coordinates.tsv"))
#
#recommended_tracks <- tibble::tribble(
#  ~genome,                                    ~track,                                                ~url,
#  "Cyprinus_carpio_carpio.Cypcar_WagV4.0",    "Mid somites ATAC (REP1) bigWig",                      params$inputs$atac_bigwigs$Msomites,
#  "Cyprinus_carpio_carpio.Cypcar_WagV4.0",    "Mid somites ChromHMM dense bigBed",                   params$inputs$chromhmm_dense_bb$Msomites,
#  "Cyprinus_carpio_carpio.Cypcar_WagV4.0",    "Mid somites PADRE bigBed",                            params$inputs$padres_bb$Msomites,
#  "Cyprinus_carpio_carpio.Cypcar_WagV4.0",    "Ensembl 113 GTF",                                     params$inputs$annotation_gtf_carp,
#  "Danio_rerio.GRCz11",                       "prim-5 ZF ATAC bigWig (Skarmeta Lab)",                params$inputs$zf_atac_mid_bigwig,
#  "Danio_rerio.GRCz11",                       "prim-5 ZF cPADREs BED",                               params$inputs$zf_prim5_cpadres_bed
#)
#write_tsv(recommended_tracks, table_path("figure_5d_recommended_tracks.tsv"))
#
#message("Figure 5D browser coordinates written; load the regions above in ",
#        "UCSC/IGV together with the tracks in figure_5d_recommended_tracks.tsv.")

print_session_info()
