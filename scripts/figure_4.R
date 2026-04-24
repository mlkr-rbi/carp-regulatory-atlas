#######################################################################################
#                              Figure 4 - main panels                                 #
#######################################################################################
# Reproduces manuscript Figure 4: homology barplot (4B), per-subgenome ATAC
# heatmaps at Mid somites (4C), peak/projection JSD heatmap (4D), enh/TSS JSD
# lineplot (4E), enhancer-TSS area/bar plots (4F), rGREAT GO dotplots (4G).
#
# Panel 4A is a schematic drawn by hand and is not regenerated here.
#
# `params$params$use_cached_summary = true` short-circuits the heaviest
# computations (4B totals, 4D JSD, 4F mirror counts) and reads cached TSVs
# shipped in the repo root.
#
# Ported from FiguresTablesAlba/Figure4_v3.r + Figure4f_plots.R.
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(rtracklayer)
  library(genomation)
  library(GenomicRanges)
  library(RColorBrewer)
  library(philentropy)
  library(patchwork)
  library(clusterProfiler)
  library(rGREAT)
  library(GO.db)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()
set.seed(params$params$random_seed)

STAGES    <- params$params$dev_stages
STATES    <- params$params$chromhmm_states
STAGE_ABBR <- c(Dome = "LB", Shield = "GA", Esomites = "ES",
                Msomites = "MS", Lsomites = "LS", PreHatch = "PH")
USE_CACHE <- isTRUE(params$params$use_cached_summary)

SUBGENOME_COLOURS <- c(A = "#a18eb0", B = "#88b4aa")
HOMOLOGY_COLOURS  <- c(`Homeologous PADREs`  = "#33A02C",
                       `Homeologous regions` = "#1F78B4",
                       `Singleton PADREs`    = "#FF7F00")
PROJ_COLOURS      <- c(`Homeologous PADREs`   = "#33A02C",
                       `Homeologous regions`  = "#1F78B4",
                       `Singleton PADREs`    = "#FF7F00")

# --- Helper: assign ChromHMM state labels to PADREs ---------------------------
# Matches figure_3.R exactly: fWrap + purrr::reduce, last state wins.
# Indices c(9,8,7,2,10,1,6,5,3,4) on STATES string names replicate the
# original script's c(10,9,8,3,2,1,7,6,4,5) on alphabetically-sorted
# numeric labels "1","10","2",...,"9".
fWrap <- function(peaks, segments) {
  function(x, y) {
    x[peaks %over% segments[[y]]] <- y
    x
  }
}

relabel_homology <- function(homology) {
  dplyr::case_when(
    homology %in% c("Reciprocal overlap",
                    "Projected with overlap")    ~ "Homeologous PADREs",
    homology == "Projected without overlap"      ~ "Homeologous regions",
    homology == "Not projected"                  ~ "Singleton PADREs",
    TRUE ~ NA_character_
  )
}

# --- 4B: homology barplot ------------------------------------------------------

if (USE_CACHE) {
  totals_cached <- read_tsv(resolve_input(params$inputs$cached_figure4b_totals),
                            show_col_types = FALSE)
  df_counts <- totals_cached %>%
    select(subgenome = Subgenome,
           `Homeologous PADREs`  = Homeologous_PADREs,
           `Homeologous regions` = Homeologous_regions,
           `Singleton PADREs`    = Singleton_PADREs) %>%
    pivot_longer(-subgenome, names_to = "group", values_to = "N_peaks") %>%
    mutate(group = factor(group, levels = names(HOMOLOGY_COLOURS)))
} else {
  gr_homology <- readRDS(resolve_input(params$inputs$gr_homology_rds))
  df_counts <- gr_homology %>%
    as.data.frame() %>%
    mutate(group = relabel_homology(homology),
           group = factor(group, levels = names(HOMOLOGY_COLOURS))) %>%
    group_by(subgenome, group) %>%
    summarise(N_peaks = dplyr::n(), .groups = "drop")
}

write_tsv(df_counts, table_path("figure_4b_totals.tsv"))

pdf(figure_path("figure_4b_absolute.pdf"), height = 4, width = 2.5)
print(
  ggplot(df_counts, aes(subgenome, N_peaks, fill = group)) +
    geom_bar(stat = "identity") +
    geom_hline(yintercept = -Inf, colour = "black") +
    facet_wrap(~ group, ncol = 1, scales = "fixed") +
    scale_y_continuous(labels = scales::comma) +
    scale_fill_manual(values = HOMOLOGY_COLOURS) +
    theme_classic() +
    theme(legend.position = "none",
          strip.background = element_blank(),
          strip.text = element_blank(),
          panel.border = element_blank(),
          axis.line.x = element_line()) +
    labs(x = NULL, y = NULL)
)
dev.off()

df_perc <- df_counts %>%
  group_by(subgenome) %>%
  mutate(perc = N_peaks / sum(N_peaks) * 100) %>%
  ungroup()
write_tsv(df_perc, table_path("figure_4b_percentages.tsv"))

pdf(figure_path("figure_4b_percentages.pdf"), height = 4, width = 4)
print(
  ggplot(df_perc, aes(subgenome, perc, fill = group)) +
    geom_bar(stat = "identity", width = 0.8) +
    scale_y_continuous(labels = scales::percent_format(scale = 1)) +
    scale_fill_manual(values = HOMOLOGY_COLOURS) +
    theme_classic() +
    theme(legend.position = "none") +
    labs(x = NULL, y = NULL)
)
dev.off()

# --- 4C: Per-subgenome ATAC heatmaps at Mid somites ---------------------------
# Uses projection coordinates from aPeaksToB / bPeaksToA and the Mid-somites
# ATAC bigWig split by subgenome. Heatmap rows are grouped by projection class
# (homologous PADRE, homologous region, singleton PADRE). A cached `padres`
# object + `df_proj` classification are loaded from the projections pipeline.

env4c <- new.env()
load(resolve_input(params$inputs$padres_classes_rdata), envir = env4c)
padres_cached <- env4c$padres
load(resolve_input(params$inputs$df_proj_rdata), envir = env4c)
df_proj <- env4c$df_proj %>%
  mutate(Geneid = str_replace(Geneid, "Peak_", "Interval_"))

a_peaks_to_b <- import(resolve_input(params$inputs$a_to_b_bed))
b_peaks_to_a <- import(resolve_input(params$inputs$b_to_a_bed))

atac_msomites <- import(resolve_input(params$inputs$atac_bigwigs$Msomites))
subgenome_of  <- load_subgenome_map(resolve_input(params$inputs$subgenome_xlsx))

atac_A <- atac_msomites[subgenome_of(as.character(seqnames(atac_msomites)))
                        %in% "A"]
atac_B <- atac_msomites[subgenome_of(as.character(seqnames(atac_msomites)))
                        %in% "B"]

ms_padres <- padres_cached[["Msomites_10"]] %>%
  as.data.frame() %>%
  filter(subgenome %in% c("A", "B")) %>%
  left_join(df_proj[, c("Geneid", "group")], by = "Geneid") %>%
  mutate(group = relabel_homology(group)) %>%
  mutate(group = factor(group, levels = names(PROJ_COLOURS))) %>%
  filter(name != "Quies") %>%
  GRanges()

peak_mat_a <- ms_padres[ms_padres$subgenome == "A"]
peak_mat_b <- ms_padres[ms_padres$subgenome == "B"]

padres_stage <- padres_cached[["Msomites_10"]] %>%
  as.data.frame() %>%
  dplyr::select(Geneid, name)

build_proj_matrix <- function(proj_gr, df_proj_sub, peak_mat_sub) {
  proj_df <- proj_gr %>%
    as.data.frame() %>%
    dplyr::rename(Geneid = name) %>%
    left_join(df_proj_sub[, c("Geneid", "group")], by = "Geneid") %>%
    left_join(padres_stage, by = "Geneid") %>%
    mutate(group = relabel_homology(group)) %>%
    mutate(group = factor(group, levels = names(PROJ_COLOURS))) %>%
    filter(name != "Quies") %>%
    GRanges()

  singletons <- peak_mat_sub[peak_mat_sub$group == "Singleton PADREs"]
  score      <- rep(0, length(singletons))
  md         <- mcols(singletons)[, c("Geneid", "group", "name")]
  mcols(singletons) <- cbind(md[, "Geneid", drop = FALSE], score,
                             md[, c("group", "name")])
  colnames(mcols(singletons)) <- c("Geneid", "score", "group", "name")

  c(proj_df, singletons)
}

projA <- build_proj_matrix(a_peaks_to_b,
                           df_proj %>% filter(subgenome == "A"),
                           peak_mat_a)
projB <- build_proj_matrix(b_peaks_to_a,
                           df_proj %>% filter(subgenome == "B"),
                           peak_mat_b)

make_score_matrix <- function(windows, target) {
  ScoreMatrixBin(windows    = as(resize(windows, 4000, fix = "center"),
                                 "GRanges"),
                 target     = target,
                 weight.col = "score",
                 bin.num    = 400,
                 strand.aware = TRUE)
}

matrix_a_peaks <- make_score_matrix(peak_mat_a, atac_A)
matrix_a_proj  <- make_score_matrix(projA,      atac_B)
matrix_b_peaks <- make_score_matrix(peak_mat_b, atac_B)
matrix_b_proj  <- make_score_matrix(projB,      atac_A)

matrices_A <- intersectScoreMatrixList(
  ScoreMatrixList(list(matrix_a_peaks, matrix_a_proj)))
matrices_B <- intersectScoreMatrixList(
  ScoreMatrixList(list(matrix_b_peaks, matrix_b_proj)))
names(matrices_A) <- c("A PADREs", "B homeologous")
names(matrices_B) <- c("B PADREs", "A homeologous")

# Row groups are read off the intersected matrix rownames, which index into the
# projection GRanges (the 2nd matrix in each list).
group_rows_by_projection <- function(mats, proj_gr, levs) {
  grp <- proj_gr$group[as.integer(rownames(mats[[2]]))]
  grp <- factor(grp, levels = levs)
  grp <- droplevels(grp)
  ord <- order(grp)
  mats_ord <- lapply(mats, function(m) m[ord, ])
  list(mats = mats_ord, group = grp[ord])
}

insert_separators <- function(mats, group) {
  hom_p_idx <- which(group == "Homeologous PADREs")
  hom_r_idx <- which(group == "Homeologous regions")
  sing_idx  <- which(group == "Singleton PADREs")

  n_line <- max(5,   round(length(group) * 0.002))
  n_gap  <- max(200, round(length(group) * 0.05))
  ncol_m <- ncol(mats[[1]])
  sep_line <- matrix(NA_real_, nrow = n_line, ncol = ncol_m)
  sep_gap  <- matrix(NA_real_, nrow = n_gap,  ncol = ncol_m)

  mat_list <- lapply(mats, function(m) {
    new_mat <- rbind(as.matrix(m)[hom_p_idx, ], sep_line,
                     as.matrix(m)[hom_r_idx, ], sep_gap,
                     as.matrix(m)[sing_idx,  ])
    new("ScoreMatrix", new_mat)
  })
  names(mat_list) <- names(mats)
  class(mat_list) <- "ScoreMatrixList"

  group_v2 <- factor(
    c(rep("Homeologous PADREs",  length(hom_p_idx)),
      rep("line",               n_line),
      rep("Homeologous regions", length(hom_r_idx)),
      rep("gap",                n_gap),
      rep("Singleton PADREs",   length(sing_idx))),
    levels = c("Homeologous PADREs", "line",
               "Homeologous regions", "gap", "Singleton PADREs"))

  list(mats = mat_list, group = group_v2)
}

sep_colours <- c(PROJ_COLOURS,
                 line = "black",
                 gap  = "white")[c("Homeologous PADREs", "line",
                                   "Homeologous regions", "gap",
                                   "Singleton PADREs")]

plot_heatmap_panel <- function(mats_grouped, path) {
  tmp <- insert_separators(mats_grouped$mats, mats_grouped$group)
  pdf(path, height = 3, width = 4)
  multiHeatMatrix(tmp$mats, col = brewer.pal(9, "Blues"),
                  xcoords = c(-2000, 2000), group = tmp$group,
                  order = FALSE, group.col = sep_colours,
                  cex.lab = .5, cex.axis = .5, cex.legend = .5,
                  winsorize = c(0, 99), common.scale = TRUE)
  dev.off()
}

plot_score_plot <- function(mats_grouped, path) {
  mats  <- mats_grouped$mats
  group <- mats_grouped$group
  position_values <- seq(-2000, 2000, length.out = ncol(mats[[1]]))
  groups_lvl <- levels(group)
  pdf(path, height = 2.75, width = 6.463)
  par(mfrow = c(1, length(mats)), mar = c(4, 4, 2, 1))
  for (i in seq_along(mats)) {
    mat <- mats[[i]]
    plot(NULL, xlim = range(position_values), ylim = c(0, 0.8),
         xlab = "Position relative to center", ylab = "Average signal",
         cex.lab = 0.7, main = names(mats)[i])
    for (g in seq_along(groups_lvl)) {
      avg <- colMeans(mat[group == groups_lvl[g], , drop = FALSE],
                      na.rm = TRUE)
      q99 <- quantile(avg, 0.99, na.rm = TRUE)
      avg[avg > q99] <- q99
      lines(position_values, avg, col = PROJ_COLOURS[groups_lvl[g]],
            lwd = 1)
    }
    legend("topright", legend = groups_lvl, col = PROJ_COLOURS[groups_lvl],
           lty = 1, lwd = 1, cex = 0.5, bty = "n")
  }
  dev.off()
}

grp_a <- group_rows_by_projection(matrices_A, projA, names(PROJ_COLOURS))
grp_b <- group_rows_by_projection(matrices_B, projB, names(PROJ_COLOURS))

plot_heatmap_panel(grp_a, figure_path("figure_4c_subgenomeA_heatmap.pdf"))
plot_heatmap_panel(grp_b, figure_path("figure_4c_subgenomeB_heatmap.pdf"))
plot_score_plot(grp_a, figure_path("figure_4c_subgenomeA_scoreplot.pdf"))
plot_score_plot(grp_b, figure_path("figure_4c_subgenomeB_scoreplot.pdf"))

# --- 4D + 4E: JSD between peaks and projections ------------------------------
# Cached-path: read Figure4d_JSD_heatmap.tsv and Figure4e_JSD_divergence.tsv.

if (USE_CACHE) {
  jsd_pp <- read_tsv(resolve_input(params$inputs$cached_figure4d_jsd_heatmap),
                     show_col_types = FALSE)
  colnames(jsd_pp)[1] <- "Projections"
  jsd_pp_long <- jsd_pp %>%
    pivot_longer(-Projections, names_to = "Peaks", values_to = "JSD") %>%
    mutate(Projections = factor(Projections,
                               levels = unname(STAGE_ABBR)),
           Peaks       = factor(Peaks,
                               levels = unname(STAGE_ABBR)))
  write_tsv(jsd_pp_long, table_path("figure_4d_jsd_heatmap.tsv"))

  jsd_long <- read_tsv(resolve_input(params$inputs$cached_figure4e_jsd_div),
                       show_col_types = FALSE) %>%
    pivot_longer(-Stage, names_to = "subgenome_padre", values_to = "value") %>%
    separate(subgenome_padre, into = c("subgenome", "PADRE"), sep = "_",
             remove = FALSE) %>%
    mutate(PADRE = str_to_lower(PADRE),
           stage = factor(Stage, levels = unname(STAGE_ABBR)))
  write_tsv(jsd_long, table_path("figure_4e_jsd_divergence.tsv"))
} else {
  chromhmm_paths <- resolve_inputs(params$inputs$chromhmm_dense_bb)
  chromhmm_segs  <- lapply(chromhmm_paths, import)
  names(chromhmm_segs) <- paste0(names(chromhmm_segs), "_10")
  chromHMMSegmentsList <- lapply(chromhmm_segs, function(x) split(x, x$name))
  chromHMMSegmentsList <- lapply(chromHMMSegmentsList, function(x) {
    x[STATES[c(9, 8, 7, 2, 10, 1, 6, 5, 3, 4)]]
  })

  padre_counts <- read_tsv(resolve_input(params$inputs$padres_counts),
                          comment = "#", show_col_types = FALSE) %>%
    mutate(subgenome = subgenome_of(.data$Chr))
  peaks <- makeGRangesFromDataFrame(padre_counts, keep.extra.columns = TRUE)

  padres_state <- lapply(names(chromHMMSegmentsList), function(nm) {
    labels <- purrr::reduce(
      names(chromHMMSegmentsList[[nm]]),
      fWrap(peaks, chromHMMSegmentsList[[nm]]),
      .init = vector(mode = "character", length = length(peaks))
    )
    tmp <- peaks
    tmp$name <- labels
    tmp
  })
  names(padres_state) <- names(chromHMMSegmentsList)

  # Per-stage TPM + fold-enrichment matrix for peaks
  peak_meta <- as_tibble(mcols(peaks))
  stage_totals <- peak_meta %>%
    pivot_longer(cols = matches("_R[1-3]"),
                 names_to = "sample", values_to = "count") %>%
    mutate(stage = str_remove(sample, "_R[1-3]")) %>%
    group_by(Geneid, stage) %>%
    summarise(stage_total = sum(count, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = stage, values_from = stage_total,
                names_glue = "{stage}_total")
  mcols(peaks) <- peak_meta %>% inner_join(stage_totals, by = "Geneid")

  cre_sizes <- peaks$Length
  tpm <- function(x) {
    f <- x / cre_sizes
    f / sum(f) * 1e6
  }
  fe_peaks <- as.data.frame(peaks) %>%
    mutate(across(contains("total"), tpm)) %>%
    mutate(across(contains("total"), ~ .x / mean(.x)))
  rownames(fe_peaks) <- fe_peaks$Geneid
  total_tpm <- fe_peaks %>%
    dplyr::select(contains("total")) %>%
    rename_with(~ str_remove(., "\\.mLb.*"))
  total_tpm <- total_tpm %>%
    dplyr::select(Late_blastula, Gastrula, Early_segmentation,
           Mid_segmentation, Late_segmentation, Prehatching)
  colnames(total_tpm) <- STAGES

  # Per-stage TPM for projections
  proj_counts <- read_tsv(resolve_input(params$inputs$projection_counts),
                         comment = "#", show_col_types = FALSE) %>%
    mutate(subgenome = subgenome_of(.data$Chr))

  enumerated_stages <- paste0(c("03_", "02_", "01_", "05_", "04_", "06_"),
                              str_remove(basename(colnames(proj_counts)[7:12]),
                                         "_merged.bam"))
  colnames(proj_counts)[7:12] <- enumerated_stages
  proj_counts <- relocate(proj_counts,
                          c(colnames(proj_counts)[1:6],
                            sort(enumerated_stages)))

  projections <- makeGRangesFromDataFrame(proj_counts,
                                         keep.extra.columns = TRUE)
  padres_proj_state <- lapply(names(chromHMMSegmentsList), function(nm) {
    labels <- purrr::reduce(
      names(chromHMMSegmentsList[[nm]]),
      fWrap(projections, chromHMMSegmentsList[[nm]]),
      .init = vector(mode = "character", length = length(projections))
    )
    tmp <- projections
    tmp$name <- labels
    tmp
  })
  names(padres_proj_state) <- names(chromHMMSegmentsList)

  cre_sizes <- projections$Length
  tpm_projections <- as.data.frame(projections) %>%
    mutate(across(c(8:13), tpm)) %>%
    mutate(across(c(8:13), ~ .x / mean(.x)))
  rownames(tpm_projections) <- tpm_projections$Geneid
  total_proj_tpm <- tpm_projections %>% dplyr::select(contains("X"))
  colnames(total_proj_tpm) <- STAGES

  # --- 4D: peak vs projection JSD heatmap ---
  total_tpm_f <- total_tpm[rownames(total_proj_tpm), ]
  tp <- t(as.matrix(total_tpm_f))
  pp <- t(as.matrix(total_proj_tpm))
  rownames(tp) <- paste0("peak_", rownames(tp))
  rownames(pp) <- paste0("proj_", rownames(pp))

  jsd_pp <- JSD(rbind(tp, pp), est.prob = "empirical")
  colnames(jsd_pp) <- c(rownames(tp), rownames(pp))
  rownames(jsd_pp) <- c(rownames(tp), rownames(pp))

  jsd_pp_long <- as.data.frame(as.table(as.matrix(jsd_pp))) %>%
    mutate(Var1 = as.character(Var1),
           Var2 = as.character(Var2),
           out  = (str_detect(Var1, "peak") & str_detect(Var2, "peak")) |
                  (str_detect(Var1, "proj") & str_detect(Var2, "proj"))) %>%
    filter(!out) %>%
    mutate(flag = ifelse(Var1 < Var2,
                         paste0(Var1, "_", Var2),
                         paste0(Var2, "_", Var1))) %>%
    distinct(flag, .keep_all = TRUE) %>%
    transmute(Projections = str_replace(Var1, "proj_", ""),
              Peaks       = str_replace(Var2, "peak_", ""),
              JSD         = Freq) %>%
    mutate(Projections = factor(Projections, levels = STAGES),
           Peaks       = factor(Peaks,       levels = STAGES))
  levels(jsd_pp_long$Projections) <- unname(STAGE_ABBR[STAGES])
  levels(jsd_pp_long$Peaks)       <- unname(STAGE_ABBR[STAGES])

  write_tsv(jsd_pp_long, table_path("figure_4d_jsd_heatmap.tsv"))

  # --- 4E: enh/tss JSD lineplot ---
  ordered_padres      <- padres_state[paste0(STAGES, "_10")]
  ordered_padres_proj <- padres_proj_state[paste0(STAGES, "_10")]
  names(ordered_padres)      <- STAGES
  names(ordered_padres_proj) <- STAGES

  jsd_per_stage <- lapply(STAGES, function(stage) {
    padres_s <- ordered_padres[[stage]]
    proj_s   <- ordered_padres_proj[[stage]]

    filter_features <- function(mask_gr, states, sg) {
      as.data.frame(mask_gr) %>%
        filter(Geneid %in% proj_s$Geneid,
               name %in% states,
               subgenome == sg)
    }

    enh_a <- filter_features(padres_s, "EnhA", "A")
    enh_b <- filter_features(padres_s, "EnhA", "B")
    tss_a <- filter_features(padres_s, c("TssA1", "TssA2"), "A")
    tss_b <- filter_features(padres_s, c("TssA1", "TssA2"), "B")

    row_for <- function(df) {
      peak_col <- total_tpm %>%
        mutate(Geneid = rownames(.)) %>%
        filter(Geneid %in% df$Geneid) %>%
        pull(.data[[stage]])
      proj_col <- total_proj_tpm %>%
        mutate(Geneid = rownames(.)) %>%
        filter(Geneid %in% df$Geneid) %>%
        pull(.data[[stage]])
      rbind(peak_col, proj_col)
    }

    tibble(
      stage     = rep(stage, 2),
      subgenome = c("A", "B"),
      enh = c(JSD(row_for(enh_a), est.prob = "empirical"),
              JSD(row_for(enh_b), est.prob = "empirical")),
      tss = c(JSD(row_for(tss_a), est.prob = "empirical"),
              JSD(row_for(tss_b), est.prob = "empirical"))
    )
  })

  jsd_long <- bind_rows(jsd_per_stage) %>%
    pivot_longer(enh:tss, names_to = "PADRE", values_to = "value") %>%
    mutate(stage     = factor(stage, levels = STAGES),
           subgenome = factor(subgenome, levels = c("A", "B")),
           subgenome_padre = paste0(subgenome, "_", PADRE))
  levels(jsd_long$stage) <- unname(STAGE_ABBR[STAGES])
  write_tsv(jsd_long, table_path("figure_4e_jsd_divergence.tsv"))
}

pdf(figure_path("figure_4d_jsd_heatmap.pdf"), height = 3, width = 4)
print(
  ggplot(jsd_pp_long, aes(Peaks, Projections, fill = JSD)) +
    geom_tile(colour = "black", linewidth = 0.3) +
    scale_fill_gradient2(low = "#b2182b", mid = "#f7f7f7", high = "#2166ac",
                         midpoint = mean(jsd_pp_long$JSD),
                         name = "Jensen-Shannon distance") +
    coord_fixed() +
    theme_minimal() +
    labs(x = "Peaks", y = "Projections",
         title = "JSD between peaks and projections across stages") +
    theme(axis.text.x = element_text(hjust = 1, vjust = 1, size = 8),
          axis.text.y = element_text(size = 8),
          axis.title  = element_text(size = 9),
          plot.title  = element_text(size = 9, hjust = 0.5),
          legend.title = element_text(size = 9),
          legend.text  = element_text(size = 8),
          panel.grid = element_blank())
)
dev.off()

y_max <- max(jsd_long$value, na.rm = TRUE) * 1.1
for (with_legend in c(FALSE, TRUE)) {
  out <- if (with_legend) "figure_4e_jsd_legend.pdf" else "figure_4e_jsd.pdf"
  pdf(figure_path(out), height = 3.117, width = 4.417)
  print(
    ggplot(jsd_long, aes(stage, value, group = subgenome_padre,
                         colour = subgenome, linetype = PADRE)) +
      geom_line(linewidth = 1.5) +
      geom_point(size = 2) +
      scale_color_manual(values = c(A = "#9b7cb5", B = "#69b3a2"),
                         name = "Subgenome") +
      theme_classic() +
      theme(axis.ticks.x = element_line(),
            axis.ticks.y = element_line(),
            legend.position = if (with_legend) "right" else "none",
            plot.title = element_text(size = 9)) +
      labs(x = NULL, y = NULL,
           title = "JSD between peaks and projections across stages") +
      scale_y_continuous(expand = c(0, 0), limits = c(0, y_max))
  )
  dev.off()
}

# --- 4F: enhancer / TSS area and bar plots -----------------------------------

if (USE_CACHE) {
  f4f <- read_tsv(resolve_input(params$inputs$cached_figure4f_homeologous),
                  show_col_types = FALSE)
  totals <- tibble(
    stage = rep(f4f$Stage, 4),
    subgenome = rep(rep(c("A", "B"), each = nrow(f4f)), 2),
    feature = rep(c("Enhancers", "TSS"), each = nrow(f4f) * 2),
    N_total = c(f4f$Enh_A_total, f4f$Enh_B_total,
                f4f$TSS_A_total, f4f$TSS_B_total),
    perc    = c(f4f$Enh_A_pct, f4f$Enh_B_pct,
                f4f$TSS_A_pct, f4f$TSS_B_pct))
} else {
  mirror_enh <- readRDS(resolve_input(params$inputs$mirror_enh_rds))
  mirror_tss <- readRDS(resolve_input(params$inputs$mirror_tss_rds))



  summarise_mirror <- function(mirror, feature_label) {
    per_cat <- mirror %>%
      group_by(stage, subgenome, category) %>%
      dplyr::summarise(N = dplyr::n(), .groups = "drop")
    totals <- per_cat %>%
      group_by(stage, subgenome) %>%
      summarise(N_total = sum(N), .groups = "drop")
    per_cat %>%
      inner_join(totals, by = c("stage", "subgenome")) %>%
      mutate(perc = round(N / N_total * 100, 1)) %>%
      filter(category == "Less accessible chrom") %>%
      mutate(feature = feature_label) %>%
      dplyr::select(stage, subgenome, feature, N_total, perc)
  }

  totals <- bind_rows(
    summarise_mirror(mirror_enh, "Enhancers"),
    summarise_mirror(mirror_tss, "TSS")
  )
}

totals <- totals %>%
  mutate(stage     = factor(canonicalise_stage(str_remove(stage, "^\\d+_")), levels = STAGES),
         subgenome = factor(subgenome, levels = c("A", "B")),
         feature   = factor(feature,   levels = c("Enhancers", "TSS")))
levels(totals$stage) <- unname(STAGE_ABBR[STAGES])

write_tsv(totals, table_path("figure_4f_homeologous_totals.tsv"))

fig4f_panel <- function(df, with_legend = FALSE) {
  pA <- ggplot(df) +
    geom_bar(aes(stage, N_total, fill = subgenome),
             stat = "identity", position = "dodge", alpha = 0.8, width = 0.7) +
    theme_classic() +
    theme(axis.title = element_blank(),
          axis.text.x = element_blank(),
          plot.title = element_blank(),
          legend.position = if (with_legend) "top" else "none") +
    scale_fill_manual(values = SUBGENOME_COLOURS) +
    scale_y_continuous(limits = c(0, 15000),
                       breaks = seq(0, 15000, by = 5000),
                       labels = scales::comma)

  pB <- ggplot(df) +
    geom_area(data = subset(df, subgenome == "B"),
              aes(x = stage, y = perc, fill = "B", group = 1), alpha = 0.5) +
    geom_area(data = subset(df, subgenome == "A"),
              aes(x = stage, y = perc, fill = "A", group = 1), alpha = 0.5) +
    theme_classic() +
    theme(axis.title = element_blank(),
          axis.text.x = element_blank(),
          plot.title = element_blank(),
          legend.position = "none") +
    scale_fill_manual(values = SUBGENOME_COLOURS) +
    scale_y_continuous(labels = abs, limits = c(0, 15),
                       breaks = seq(0, 15, by = 5))
  list(bar = pA, area = pB)
}

enh_panels <- fig4f_panel(totals %>% filter(feature == "Enhancers")) 
tss_panels <- fig4f_panel(totals %>% filter(feature == "TSS"))

pdf(figure_path("figure_4f.pdf"), height = 6, width = 3.5)
print((tss_panels$bar + tss_panels$area +
       enh_panels$bar + enh_panels$area) +
      plot_layout(ncol = 1, axis_titles = "collect",
                  guides = "collect",
                  heights = rep(0.8, 4)))
dev.off()

# --- 4G: rGREAT GO dotplots ---------------------------------------------------

go_env <- new.env()
load(resolve_input(params$inputs$go_env_rdata), envir = go_env)

go_depth <- vapply(as.list(GOBPANCESTOR),
                   function(x) length(stats::na.omit(x)), integer(1))

great_to_df <- function(great_obj) {
  tb <- getEnrichmentTable(great_obj)
  tb$go_depth <- go_depth[tb$id]
  tb <- tb %>%
    filter(p_adjust < 0.05,
           observed_gene_hits > 10,
           gene_set_size < 1500,
           go_depth > 4,
           description != "")
  tb %>%
    mutate(GeneRatio = paste0(observed_gene_hits, "/", gene_set_size)) %>%
    transmute(ID = id, Description = description,
              GeneRatio, BgRatio = gene_set_size,
              pvalue = p_value, p.adjust = p_adjust,
              qvalue = p_adjust_hyper, Count = observed_gene_hits) %>%
    mutate(GeneRatio_num = vapply(
             str_split(GeneRatio, "/"),
             function(r) as.numeric(r[1]) / as.numeric(r[2]),
             numeric(1))) %>%
    arrange(desc(GeneRatio_num))
}

go_dotplot <- function(df, top_n = NULL) {
  df2 <- if (!is.null(top_n)) head(df, top_n) else df
  ggplot(df2, aes(GeneRatio_num,
                  reorder(Description, GeneRatio_num),
                  size = Count, colour = p.adjust)) +
    geom_point(shape = 16) +
    labs(x = "Gene ratio") +
    theme_classic() +
    theme(axis.title.y = element_blank()) +
    scale_color_distiller(palette = "RdBu", trans = "log10", direction = 1) +
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.05))) +
    scale_size(range = c(4, 12)) +
    scale_y_discrete(labels = scales::label_wrap(30))
}

enh_df <- great_to_df(go_env$enh_great_list[["04_Mid_segmentation"]])
tss_df <- great_to_df(go_env$tss_great_list[["03_Early_segmentation"]])

write_tsv(enh_df, table_path("figure_4g_enhancer_go.tsv"))
write_tsv(tss_df, table_path("figure_4g_tss_go.tsv"))

pdf(figure_path("figure_4g_enhancer_go.pdf"), width = 6, height = 8)
print(go_dotplot(enh_df, top_n = 10))
dev.off()
pdf(figure_path("figure_4g_tss_go.pdf"), width = 6, height = 8)
print(go_dotplot(tss_df))
dev.off()

p_combined <- go_dotplot(enh_df, top_n = 10) + go_dotplot(tss_df) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",
        legend.box = "horizontal",
        legend.title = element_text(size = 11),
        legend.text  = element_text(size = 9),
        legend.key.size = unit(0.4, "cm"),
        text = element_text(size = 14),
        axis.text = element_text(size = 12),
        axis.title = element_text(size = 13)) &
  scale_size(range = c(3, 11))

ggsave(figure_path("figure_4g_combined.pdf"), plot = p_combined,
       width = 10, height = 8)

print_session_info()
