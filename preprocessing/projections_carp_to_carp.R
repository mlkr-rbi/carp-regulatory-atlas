#######################################################################################
#              Carp subgenome-to-subgenome PADRE projections                           #
#######################################################################################
# Liftovers PADREs between the A and B subgenomes of C. carpio, filters the
# result to peaks that map to the matching homeologous chromosome, and writes
# the intermediates consumed by Figure 4 and the permissive-set stats.
#
# Outputs (cached for figure scripts):
#   - data/_cache/padres_classes.RData  (PADREs GRangesList, one entry per stage)
#   - data/_cache/df_proj.RData         (barplot data frame)
#   - data/_cache/GR_homology.rds       (peaks with homology label)
#   - data/_cache/peaks_homolg_list.rds (reciprocal id map)
#   - data/_cache/common_peaks_id.RData (reciprocal id table)
#   - data/_cache/a_peaks_to_b.rds, data/_cache/b_peaks_to_a.rds
# Tables:
#   - results/tables/aPeaksToB.bed, bPeaksToA.bed
#   - results/tables/a_all_fields.tsv, b_all_fields.tsv
# Figures:
#   - results/figures/projections_carp_carp_barplot.pdf (+ v2)
#
# Ported from Projections/CarpProjections_v3.r.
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

# --- ChromHMM dense -> GRangesList by state ---------------------------------
chromhmm_paths <- resolve_inputs(params$inputs$chromhmm_dense_bb)
chromhmm_segs <- lapply(chromhmm_paths, import)
names(chromhmm_segs) <- paste0(names(chromhmm_segs), "_10")
chromhmm_segs <- lapply(chromhmm_segs, function(segs) {
  segs$name <- as.vector(state_index_to_name[as.character(segs$name)])
  segs
})

# --- PADRE counts -> GRanges with subgenome column --------------------------
atac_expression <- read_tsv(resolve_input(params$inputs$consensus_peak_counts),
                            comment = "#", show_col_types = FALSE) %>%
  mutate(subgenome = determine_subgenome(Chr))

peaks <- makeGRangesFromDataFrame(atac_expression, keep.extra.columns = TRUE)

# --- Assign ChromHMM state label (last state in priority wins) ---------------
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

padres <- lapply(chromhmm_segs, assign_state_labels, peaks_gr = peaks)
save(padres, file = file.path(.cache_dir(), "padres_classes.RData"))

# --- Split PADREs by subgenome ----------------------------------------------
a_peaks <- padres[[1]][which(padres[[1]]$subgenome == "A")]
b_peaks <- padres[[1]][which(padres[[1]]$subgenome == "B")]

a_peaks <- a_peaks[, c("Geneid", "subgenome", "name")]
b_peaks <- b_peaks[, c("Geneid", "subgenome", "name")]

write.table(as.data.frame(a_peaks), table_path("a_all_fields.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(as.data.frame(b_peaks), table_path("b_all_fields.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Unstranded projection
strand(a_peaks) <- "*"
strand(b_peaks) <- "*"

# --- LiftOver between subgenomes --------------------------------------------
aToB <- import.chain(resolve_input(params$inputs$liftover_a_to_b))
bToA <- import.chain(resolve_input(params$inputs$liftover_b_to_a))

project_and_reduce <- function(src_peaks, chain) {
  lifted <- liftOver(src_peaks, chain)
  names(lifted) <- src_peaks$Geneid
  lifted <- reduce(lifted, min.gapwidth = 300)
  unlist(lifted[elementNROWS(lifted) == 1])
}

a_peaks_to_b <- project_and_reduce(a_peaks, aToB)
b_peaks_to_a <- project_and_reduce(b_peaks, bToA)

# --- Homeologous-chromosome sanity check ------------------------------------
homeolog_filter <- function(projected, src_peaks, chr_map) {
  target_chr <- chr_map[as.character(seqnames(projected))]
  src_geneids <- split(mcols(src_peaks)$Geneid,
                       as.character(seqnames(src_peaks)))
  ok <- mapply(function(chr, gid) {
    if (is.na(chr) || is.na(gid)) return(NA)
    gid %in% src_geneids[[chr]]
  }, chr = target_chr, gid = names(projected))
  projected$chr_check <- ok
  projected[!is.na(ok) & ok]
}

b2a_chr <- setNames(sub_genomes$A_ensembl_id, sub_genomes$B_ensembl_ID)
a2b_chr <- setNames(sub_genomes$B_ensembl_ID, sub_genomes$A_ensembl_id)

a_peaks_to_b <- homeolog_filter(a_peaks_to_b, a_peaks, b2a_chr)
b_peaks_to_a <- homeolog_filter(b_peaks_to_a, b_peaks, a2b_chr)

saveRDS(a_peaks_to_b, file.path(.cache_dir(), "a_peaks_to_b.rds"))
saveRDS(b_peaks_to_a, file.path(.cache_dir(), "b_peaks_to_a.rds"))

export(a_peaks_to_b, table_path("aPeaksToB.bed"), format = "BED")
export(b_peaks_to_a, table_path("bPeaksToA.bed"), format = "BED")

# --- Overlaps and reciprocal matching ---------------------------------------
a_overlaps <- subsetByOverlaps(a_peaks_to_b, b_peaks, ignore.strand = TRUE)
b_overlaps <- subsetByOverlaps(b_peaks_to_a, a_peaks, ignore.strand = TRUE)

reciprocal_map <- function(projected, target_peaks) {
  hits <- findOverlaps(projected, target_peaks)
  data.frame(
    a_peak_id = names(projected)[queryHits(hits)],
    b_peak_id = mcols(target_peaks)$Geneid[subjectHits(hits)]) %>%
    mutate(new_id = paste0("p_",
                            str_replace(a_peak_id, "Interval_", ""), "_",
                            str_replace(b_peak_id, "Interval_", "")))
}

common_peaks_b <- reciprocal_map(a_peaks_to_b, b_peaks)
common_peaks_a <- reciprocal_map(b_peaks_to_a, a_peaks) %>%
  dplyr::rename(b_peak_id = a_peak_id, a_peak_id = b_peak_id) %>%
  dplyr::select(a_peak_id, b_peak_id, new_id)

common_peaks_id <- common_peaks_b %>%
  dplyr::select(new_id) %>%
  inner_join(common_peaks_a, by = "new_id") %>%
  group_by(a_peak_id) %>% filter(dplyr::n() == 1) %>% ungroup() %>%
  group_by(b_peak_id) %>% filter(dplyr::n() == 1) %>% ungroup()

save(common_peaks_id, file = file.path(.cache_dir(), "common_peaks_id.RData"))

# Homeologous id list
peaks_homolg_list <- bind_rows(
  common_peaks_a %>% dplyr::rename(Geneid = a_peak_id, homolog_id = b_peak_id) %>%
    dplyr::select(Geneid, homolog_id),
  common_peaks_b %>% dplyr::rename(Geneid = b_peak_id, homolog_id = a_peak_id) %>%
    dplyr::select(Geneid, homolog_id))
saveRDS(peaks_homolg_list, file.path(.cache_dir(), "peaks_homolg_list.rds"))

# Reciprocal overlaps filtered by id
a_reciprocal <- a_overlaps[names(a_overlaps) %in% common_peaks_id$a_peak_id]
b_reciprocal <- b_overlaps[names(b_overlaps) %in% common_peaks_id$b_peak_id]

# --- GR_homology: per-peak projection category ------------------------------
classify_homology <- function(peaks_gr, not_projected_ids, reciprocal_names,
                              overlap_names, projected_names) {
  peaks_gr %>%
    mutate(homology = dplyr::case_when(
             Geneid %in% not_projected_ids       ~ "Not projected",
             Geneid %in% reciprocal_names        ~ "Reciprocal overlap",
             Geneid %in% overlap_names           ~ "Projected with overlap",
             Geneid %in% projected_names         ~ "Projected without overlap",
             TRUE                                ~ NA_character_))
}

a_not_in_b <- a_peaks[!(a_peaks$Geneid %in% names(a_peaks_to_b))]
b_not_in_a <- b_peaks[!(b_peaks$Geneid %in% names(b_peaks_to_a))]

a_homology <- classify_homology(a_peaks, a_not_in_b$Geneid,
                                names(a_reciprocal), names(a_overlaps),
                                names(a_peaks_to_b))
b_homology <- classify_homology(b_peaks, b_not_in_a$Geneid,
                                names(b_reciprocal), names(b_overlaps),
                                names(b_peaks_to_a))

GR_homology <- bind_ranges(a_homology, b_homology)
saveRDS(GR_homology, file.path(.cache_dir(), "GR_homology.rds"))

# --- Barplot data frame (df_proj) -------------------------------------------
to_df <- function(peaks_gr) {
  peaks_gr %>%
    as.data.frame() %>%
    mutate(group = case_when(
             Geneid %in% a_not_in_b$Geneid       ~ "Not projected",
             Geneid %in% b_not_in_a$Geneid       ~ "Not projected",
             Geneid %in% names(a_reciprocal)     ~ "Reciprocal overlap",
             Geneid %in% names(b_reciprocal)     ~ "Reciprocal overlap",
             Geneid %in% names(a_overlaps)       ~ "Projected with overlap",
             Geneid %in% names(b_overlaps)       ~ "Projected with overlap",
             Geneid %in% names(a_peaks_to_b)     ~ "Projected without overlap",
             Geneid %in% names(b_peaks_to_a)     ~ "Projected without overlap",
             TRUE                                ~ NA_character_)) %>%
    dplyr::select(seqnames, Geneid, subgenome, group)
}

df_proj <- bind_rows(to_df(a_peaks), to_df(b_peaks)) %>%
  mutate(group = factor(group, levels = c("Reciprocal overlap",
                                          "Projected with overlap",
                                          "Projected without overlap",
                                          "Not projected")),
         Geneid = str_replace(Geneid, "Interval", "Peak"))

save(df_proj, file = file.path(.cache_dir(), "df_proj.RData"))

df_plot <- df_proj %>%
  group_by(subgenome, group) %>%
  summarise(N_peaks = dplyr::n(), .groups = "drop")

pdf(figure_path("projections_carp_carp_barplot.pdf"), height = 3, width = 5)
print(
  ggplot(df_plot, aes(x = subgenome, y = N_peaks, fill = group,
                      label = N_peaks)) +
    geom_bar(stat = "identity") +
    theme_minimal() +
    labs(x = "Subgenome", y = "Number of peaks", fill = "Homology group") +
    geom_text(size = 3, position = position_stack(vjust = 0.5))
)
dev.off()

# --- Barplot v2: Reciprocal + Projected-with-overlap collapsed --------------
df_proj2 <- df_proj %>%
  mutate(group2 = if_else(group == "Reciprocal overlap",
                          "Projected with overlap",
                          as.character(group)),
         group2 = factor(group2, levels = c("Projected with overlap",
                                            "Projected without overlap",
                                            "Not projected")))

df_plot2 <- df_proj2 %>%
  group_by(subgenome, group2) %>%
  summarise(N_peaks = dplyr::n(), .groups = "drop") %>%
  group_by(subgenome) %>%
  mutate(perc = N_peaks / sum(N_peaks) * 100) %>%
  ungroup()

plot_colors <- c("#33A02C", "#1F78B4", "#FF7F00")

pdf(figure_path("projections_carp_carp_barplot_v2.pdf"),
    height = 3, width = 5)
print(
  ggplot(df_plot2, aes(x = subgenome, y = N_peaks, fill = group2)) +
    geom_bar(stat = "identity") +
    geom_text(aes(label = paste0(N_peaks, "\n(", round(perc, 1), "%)")),
              size = 3, position = position_stack(vjust = 0.5)) +
    scale_y_continuous(labels = scales::comma) +
    scale_fill_manual(values = plot_colors) +
    theme_minimal() +
    labs(x = "Subgenome", y = "Number of peaks", fill = "Homology group")
)
dev.off()

# Fisher test: overlap vs no-overlap among projected peaks
fisher_data <- table(df_proj2$subgenome, df_proj2$group2)[, 1:2]
fisher_result <- fisher.test(fisher_data)
sink(table_path("projections_carp_carp_fisher.txt"))
cat("Fisher test - overlap vs no-overlap (projected peaks only)\n\n")
print(fisher_data)
print(fisher_result)
sink()

print_session_info()
