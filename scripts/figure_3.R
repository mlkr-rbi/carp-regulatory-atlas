#######################################################################################
#                              Figure 3 - main panels                                 #
#######################################################################################
# Reproduces manuscript Figure 3: ChromHMM emissions (3A), chromatin-mark heatmaps
# (3B), genome coverage (3C), PADRE count per state (3D), PADRE/CAGE overlap (3E),
# phastCons conservation by state (3F), Jensen-Shannon divergence of PADRE TPMs
# between stages (3G, plus A/B subgenome panels).
#
# Panel 3H (SOX2 browser screenshot) is NOT rendered by R. Coordinates for the
# locus are written to results/tables/figure_3h_browser_coordinates.tsv; load them
# into UCSC / IGV together with the track URLs listed in the README.
#
# Ported from FiguresTablesAlba/Figure3_v2.r (internal label "Figure 2" — legacy).
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(ComplexHeatmap)
  library(RColorBrewer)
  library(rtracklayer)
  library(txdbmaker)
  library(genomation)
  library(plyranges)
  library(CAGEr)
  library(philentropy)
  library(BSgenome.Ccarpio.Ensembl.WagV4.0)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()
set.seed(params$params$random_seed)

STAGES <- params$params$dev_stages
STATES <- params$params$chromhmm_states
STATE_COLOURS <- c(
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
STAGE_COLOURS <- c(
  Dome     = "#238443",
  Shield   = "#00BFC4",
  Esomites = "#A6CEE3",
  Msomites = "#1F78B4",
  Lsomites = "#08306B",
  PreHatch = "#6B3D2E"
)

# ChromHMM numeric-state -> name in the order the emissions file uses them.
state_index_to_name <- setNames(STATES, as.character(seq_along(STATES)))

# --- 3A: ChromHMM emission probabilities --------------------------------------

emissions <- read_tsv(resolve_input(params$inputs$chromhmm_emissions),
                     col_types = cols(.default = col_double()))
emission_mat <- as.matrix(emissions[, -1])
rownames(emission_mat) <- STATES
# Re-order rows to match the published figure.
emission_mat <- emission_mat[c(3, 6, 4, 5, 1, 10, 2, 7, 8, 9), ]

pdf(figure_path("figure_3a_emissions.pdf"), height = 2.38, width = 2.3)
Heatmap(emission_mat,
        cluster_rows = FALSE, cluster_columns = FALSE,
        show_row_dend = FALSE,
        name = "Probabilities", col = brewer.pal(9, "Blues"),
        row_names_side = "left", column_names_rot = 45,
        row_names_gp = gpar(fontsize = 8),
        column_names_gp = gpar(fontsize = 8),
        heatmap_legend_param = list(title_gp = gpar(fontsize = 8),
                                    labels_gp = gpar(fontsize = 6)))
dev.off()

# --- Load ChromHMM dense segments per stage -----------------------------------

chromhmm_paths <- resolve_inputs(params$inputs$chromhmm_dense_bb)
chromhmm_segs <- lapply(chromhmm_paths, import)
names(chromhmm_segs) <- paste0(names(chromhmm_segs), "_10")

# Re-name numeric state labels to human names.
chromhmm_segs <- lapply(chromhmm_segs, function(segs) {
  segs$name <- as.vector(state_index_to_name[as.character(segs$name)])
  segs
})

# --- 3B: ChromHMM state heatmap (Dome stage) ----------------------------------
# Sample 20k regions per state (excluding Quies) and render the ATAC / ChIP mark
# signal centered on each segment. Published panel uses the Dome stage.

dome_segs <- chromhmm_segs[["Dome_10"]]
dome_segs <- dome_segs[dome_segs$name != "Quies"]
dome_segs$name <- factor(dome_segs$name,
                         levels = STATES[c(3, 6, 4, 5, 1, 10, 2, 7, 8)])
set.seed(3141593)
dome_sample <- sample(dome_segs, min(20000L, length(dome_segs)))
dome_sample <- dome_sample[order(dome_sample$name)]

dome_tracks <- list(
  ATAC     = import(resolve_input(params$inputs$atac_bigwigs$Dome)),
  H3K4me3  = import(resolve_input(params$inputs$chip_bigwigs$Dome$H3K4me3)),
  H3K27ac  = import(resolve_input(params$inputs$chip_bigwigs$Dome$H3K27ac)),
  H3K27me3 = import(resolve_input(params$inputs$chip_bigwigs$Dome$H3K27me3))
)

seg_score_mat <- ScoreMatrixList(
  windows     = as(resize(dome_sample, 20000, fix = "center"), "GRanges"),
  targets     = dome_tracks,
  weight.col  = "score",
  bin.num     = 200
)
seg_score_mat <- intersectScoreMatrixList(seg_score_mat)
seg_groups <- dome_sample$name[as.integer(rownames(seg_score_mat$ATAC))]

state_palette_sample <- c("#A6CEE3", "#1F78B4", "#33A02C", "#B2DF8A",
                          "#E31A1C", "#FB9A99", "#FF7F00", "#6A3D9A",
                          "#CAB2D6")

pdf(figure_path("figure_3b_chromatin_heatmap.pdf"),
    width = 5.197, height = 3.388)
multiHeatMatrix(seg_score_mat, col = brewer.pal(9, "Blues"),
                xcoords = c(-20000, 20000), group = factor(seg_groups),
                order = TRUE, group.col = state_palette_sample,
                cex.lab = .5, cex.axis = .5, cex.legend = .5,
                winsorize = c(0, 97.5))
dev.off()

# --- 3C: Genome coverage per ChromHMM state per stage -------------------------

coverage_df <- lapply(chromhmm_segs, function(x) {
  total <- sum(width(x))
  as.data.frame(x) %>%
    mutate(w = .data$width) %>%
    group_by(name) %>%
    summarise(w = sum(w) / total * 100, .groups = "drop")
}) %>%
  bind_rows(.id = "stage") %>%
  filter(name != "Quies") %>%
  mutate(name = factor(name,
                       levels = rev(STATES[c(3, 6, 4, 5, 1, 10, 2, 7, 8)])),
         stage = factor(str_remove(stage, "_10$"), levels = STAGES))

write_tsv(coverage_df, table_path("figure_3c_genome_coverage.tsv"))

pdf(figure_path("figure_3c_genome_coverage.pdf"), height = 2.38, width = 2.25)
ggplot(coverage_df, aes(stage, w, fill = name)) + geom_col() +
  scale_fill_manual(values = rev(state_palette_sample)) +
  theme_classic(base_size = 8) +
  theme(legend.position = "none") +
  coord_flip() +
  labs(y = "Percentage of genome coverage [%]", x = NULL)
dev.off()

# --- Build consensus PADREs and assign ChromHMM state ------------------------

padre_counts <- read_tsv(resolve_input(params$inputs$padres_counts),
                        comment = "#", show_col_types = FALSE)
subgenome_of <- load_subgenome_map(resolve_input(params$inputs$subgenome_xlsx))
padre_counts <- padre_counts %>% mutate(subgenome = subgenome_of(.data$Chr))

peaks <- makeGRangesFromDataFrame(padre_counts, keep.extra.columns = TRUE)

# Ordered list of per-state GRanges. Custom order — the last state to overlap a
# peak "wins" when a peak overlaps multiple states.
state_order <- c(10, 9, 8, 3, 2, 1, 7, 6, 4, 5)
chromhmm_state_list <- lapply(chromhmm_segs, function(stage_gr) {
  lst <- split(stage_gr, stage_gr$name)
  lst[intersect(STATES[state_order], names(lst))]
})

assign_state_labels <- function(peaks, state_list) {
  labels <- character(length(peaks))
  for (state_name in names(state_list)) {
    hit <- overlapsAny(peaks, state_list[[state_name]])
    labels[hit] <- state_name
  }
  labels
}

padres <- lapply(chromhmm_state_list, function(stage_state_gr) {
  labels <- assign_state_labels(peaks, stage_state_gr)
  tmp <- peaks
  tmp$name <- labels
  tmp
})

# --- 3D: PADRE count per state per stage --------------------------------------

padre_per_stage <- padres %>%
  lapply(as.data.frame) %>%
  bind_rows(.id = "stage") %>%
  mutate(stage = factor(str_remove(stage, "_10$"), levels = STAGES)) %>%
  group_by(stage, name) %>%
  summarise(count = n(), .groups = "drop") %>%
  filter(name != "")

write_tsv(padre_per_stage, table_path("figure_3d_padre_counts.tsv"))

levels(padre_per_stage$stage) <- c("Dome", "Shield",
                                   "Early somitogenesis",
                                   "Mid somitogenesis",
                                   "Late somitogenesis",
                                   "Prehatch")

pdf(figure_path("figure_3d_padre_counts.pdf"), height = 3.388, width = 2.598)
padre_per_stage %>%
  mutate(segment = factor(name, levels = names(STATE_COLOURS))) %>%
  mutate(segment = fct_reorder(segment, count)) %>%
  ggplot(aes(segment, count)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(aes(colour = stage), alpha = .5) +
  scale_y_log10() +
  theme_classic(base_size = 7) +
  theme(legend.position = "none") +
  coord_flip() + annotation_logticks(sides = "b") +
  labs(x = "Segment", y = "Total number") +
  scale_color_manual(values = STAGE_COLOURS) +
  guides(color = guide_legend(nrow = 1))
dev.off()

# --- 3E: PADREs overlapping CAGE tag clusters ---------------------------------

cage_obj <- readRDS(resolve_input(params$inputs$cage_rds))
cage_tcs <- lapply(tagClustersGR(cage_obj), function(gr) {
  seqlevels(gr, pruning.mode = "coarse") <-
    seqlevels(BSgenome.Ccarpio.Ensembl.WagV4.0)
  seqinfo(gr) <- seqinfo(BSgenome.Ccarpio.Ensembl.WagV4.0)
  gr
})
# The CAGEr object stores stages in a different order than the rest of the
# pipeline — this mapping reorders them to match `chromhmm_segs`.
cage_tcs <- cage_tcs[c(3, 5, 7, 6, 8, 4)]
names(cage_tcs) <- names(chromhmm_segs)

cage_cre <- mapply(subsetByOverlaps, padres, cage_tcs)

cage_cre_long <- cage_cre %>%
  bind_ranges(.id = "stage") %>%
  as.data.frame() %>%
  mutate(stage = factor(str_remove(stage, "_10$"), levels = STAGES),
         name  = factor(name, levels = rev(STATES[c(3, 6, 4, 5, 1, 10, 2, 7, 8, 9)])))

write_tsv(cage_cre_long, table_path("figure_3e_cage_overlap.tsv"))

pdf(figure_path("figure_3e_cage_overlap.pdf"), height = 2.259, width = 3.199)
ggplot(cage_cre_long, aes(stage, fill = name)) +
  geom_bar() +
  theme_classic() +
  theme(axis.text.x = element_text(hjust = 1, size = 7),
        legend.position = "none",
        axis.text.y  = element_text(size = 6),
        axis.title.y = element_text(size = 7)) +
  scale_fill_manual(values = rev(c(state_palette_sample, "#A1A2A3"))) +
  labs(x = NULL, y = "Number of PADREs")
dev.off()

# --- 3F: phastCons conservation per PADRE per stage ---------------------------

phastcons_gr <- import(resolve_input(params$inputs$phastcons_bigwig))

# One row per PADRE with its stage labels as columns; mean phastCons score on
# the left.
named_padres <- lapply(padres, function(x) x$name) %>% bind_rows()
padres_gr <- peaks
mcols(padres_gr) <- named_padres

padre_cons <- peaks %>%
  group_by_overlaps(phastcons_gr) %>%
  summarise(cons = mean(score))

cons_df <- cbind(mcols(padres_gr)[padre_cons$query, ], cons = padre_cons$cons)
cons_long <- as.data.frame(cons_df) %>%
  mutate(cons = DescTools::Winsorize(cons)) %>%
  pivot_longer(-cons, names_to = "stage", values_to = "state") %>%
  mutate(stage = factor(str_remove(stage, "_10$"), levels = STAGES),
         state = factor(state,
                        levels = STATES[c(3, 6, 4, 5, 1, 10, 2, 7, 8, 9)])) %>%
  filter(!str_detect(state, "Flank")) %>%
  drop_na()

write_tsv(cons_long, table_path("figure_3f_conservation.tsv"))

levels(cons_long$stage) <- c("Dome", "Shield",
                             "Early somitogenesis",
                             "Mid somitogenesis",
                             "Late somitogenesis",
                             "Prehatch")

pdf(figure_path("figure_3f_conservation.pdf"), height = 4, width = 5)
ggplot(cons_long, aes(state, cons, fill = stage)) +
  geom_boxplot(outlier.size = 0.5, size = 0.3, alpha = 0.8) +
  coord_flip() +
  theme_classic() +
  theme(axis.title.y = element_blank()) +
  scale_x_discrete(limits = rev) +
  scale_fill_manual(values = STAGE_COLOURS) +
  scale_y_continuous(limits = c(0, 1.25), breaks = seq(0, 1, by = 0.25))
dev.off()

# --- 3G: Jensen-Shannon divergence across stages ------------------------------

peak_meta <- as_tibble(mcols(peaks))
long_counts <- peak_meta %>%
  pivot_longer(cols = matches("_R[1-3]"),
               names_to = "sample", values_to = "count") %>%
  mutate(stage = str_remove(sample, "_R[1-3]"))

stage_totals <- long_counts %>%
  group_by(Geneid, stage) %>%
  summarise(stage_total = sum(count, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = stage, values_from = stage_total,
              names_glue = "{stage}_total")

new_meta <- peak_meta %>% inner_join(stage_totals, by = "Geneid")
mcols(peaks) <- new_meta

cre_sizes <- peaks$Length
tpm <- function(x) {
  factor <- x / cre_sizes
  factor / sum(factor) * 1e6
}

tpm_peaks <- as.data.frame(peaks) %>%
  mutate(across(contains("total"), tpm))
fe_peaks <- tpm_peaks %>%
  mutate(across(contains("total"), ~ .x / mean(.x)))
rownames(fe_peaks) <- fe_peaks$Geneid

jsd_tidy <- function(fe_df, label) {
  total_tpm <- fe_df %>% select(contains("total"))
  jsd_mat <- t(as.matrix(total_tpm))
  rownames(jsd_mat) <- colnames(total_tpm)
  div <- JSD(jsd_mat, est.prob = "empirical")
  # `colnames(total_tpm)` preserves the input column order, which in the source
  # matrix is {Esomites, Shield, Dome, Lsomites, Msomites, PreHatch}.
  raw_stages <- str_remove(colnames(total_tpm), "_total$")
  colnames(div) <- raw_stages
  rownames(div) <- raw_stages
  as.data.frame(as.table(as.matrix(div))) %>%
    dplyr::rename(Stage1 = Var1, Stage2 = Var2, JSD = Freq) %>%
    mutate(subset = label,
           Stage1 = factor(Stage1, levels = STAGES),
           Stage2 = factor(Stage2, levels = STAGES)) %>%
    filter(as.integer(Stage1) > as.integer(Stage2))
}

jsd_all <- jsd_tidy(fe_peaks, "all")
jsd_A   <- jsd_tidy(fe_peaks %>% filter(subgenome == "A"), "A")
jsd_B   <- jsd_tidy(fe_peaks %>% filter(subgenome == "B"), "B")
jsd_all_subsets <- bind_rows(jsd_all, jsd_A, jsd_B)
write_tsv(jsd_all_subsets, table_path("figure_3g_jsd_between_stages.tsv"))

plot_jsd_heatmap <- function(df, title) {
  ggplot(df, aes(x = Stage2, y = Stage1, fill = JSD)) +
    geom_tile(colour = "black", linewidth = 0.3) +
    scale_fill_gradient2(low = "#b2182b", mid = "#f7f7f7",
                        high = "#2166ac",
                        midpoint = mean(df$JSD), name = "JSD") +
    coord_fixed() +
    theme_minimal() +
    labs(x = NULL, y = NULL, title = title) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          axis.text.y = element_text(size = 8),
          panel.grid  = element_blank())
}

pdf(figure_path("figure_3g_jsd_all.pdf"), height = 2.38, width = 3)
print(plot_jsd_heatmap(jsd_all, NULL))
dev.off()
pdf(figure_path("figure_3g_jsd_subgenomeA.pdf"), height = 3, width = 4)
print(plot_jsd_heatmap(jsd_A, "Subgenome A"))
dev.off()
pdf(figure_path("figure_3g_jsd_subgenomeB.pdf"), height = 3, width = 4)
print(plot_jsd_heatmap(jsd_B, "Subgenome B"))
dev.off()

# --- 3H: browser coordinates for SOX2 locus (Gviz replacement) ---------------

browser_coords <- tibble::tribble(
  ~panel,        ~genome,                         ~chromosome,        ~start,      ~end,       ~gene,  ~transcript,          ~strand,
  "Figure 3H",   "Cyprinus_carpio_carpio.Cypcar_WagV4.0", "CAJNDQ010000044.1",  17420033L,   17460243L,   "SOX2", "ENSCCRG00000081265", "+"
)
write_tsv(browser_coords, table_path("figure_3h_browser_coordinates.tsv"))
message("Figure 3H browser coordinates written; load the region above in UCSC/",
        "IGV together with the ATAC/ChIP/ChromHMM/PADRE tracks listed in the README.")

print_session_info()
