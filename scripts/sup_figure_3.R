#######################################################################################
#                        Supplementary Figure 3 - port                                #
#######################################################################################
# Ports FiguresTablesAlba/SupFig3.r. Produces:
#   - sup_figure_3_ensembl_vs_cage.pdf — active TSS classification by Ensembl
#     annotation support x CAGE support, faceted by stage.
#   - sup_figure_3_padres_cage_overlap.tsv — coordinate table of PADREs
#     overlapping CAGE tag clusters, per stage.
#
# The source SupFig3.r itself does not render any Gviz browser panel, so no
# browser-coordinate TSV is emitted here.
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(rtracklayer)
  library(txdbmaker)
  library(GenomicFeatures)
  library(GenomicRanges)
  library(plyranges)
  library(CAGEr)
  library(BSgenome.Ccarpio.Ensembl.WagV4.0)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()
set.seed(params$params$random_seed)

STAGES <- params$params$dev_stages
STATES <- params$params$chromhmm_states
state_index_to_name <- setNames(STATES, as.character(seq_along(STATES)))

state_order_priority <- c(10, 9, 8, 3, 2, 1, 7, 6, 4, 5)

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

# --- Ensembl TxDb ------------------------------------------------------------
txdb_carp <- makeTxDbFromGFF(resolve_input(params$inputs$annotation_gtf_carp))

# --- ChromHMM + PADREs -------------------------------------------------------

chromhmm_paths <- resolve_inputs(params$inputs$chromhmm_dense_bb)
chromhmm_segs <- lapply(chromhmm_paths, import)
names(chromhmm_segs) <- paste0(names(chromhmm_segs), "_10")
chromhmm_segs <- lapply(chromhmm_segs, function(segs) {
  segs$name <- as.vector(state_index_to_name[as.character(segs$name)])
  segs
})

padre_counts <- read_tsv(resolve_input(params$inputs$padres_counts),
                         comment = "#", show_col_types = FALSE)
subgenome_of <- load_subgenome_map(resolve_input(params$inputs$subgenome_xlsx))
padre_counts <- padre_counts %>% mutate(subgenome = subgenome_of(.data$Chr))
peaks <- makeGRangesFromDataFrame(padre_counts, keep.extra.columns = TRUE)

padres <- lapply(chromhmm_segs, assign_state_labels, peaks_gr = peaks)

# --- CAGE tag clusters -------------------------------------------------------
cage_obj <- readRDS(resolve_input(params$inputs$cage_rds))
cage_tcs <- lapply(tagClustersGR(cage_obj), function(gr) {
  seqlevels(gr, pruning.mode = "coarse") <-
    seqlevels(BSgenome.Ccarpio.Ensembl.WagV4.0)
  seqinfo(gr) <- seqinfo(BSgenome.Ccarpio.Ensembl.WagV4.0)
  gr
})
cage_tcs <- cage_tcs[c(3, 5, 7, 6, 8, 4)]
names(cage_tcs) <- names(chromhmm_segs)

# --- PADRE/CAGE overlap table -----------------------------------------------
cage_cre <- mapply(subsetByOverlaps, padres, cage_tcs)

keep_cols <- c("Geneid", "name")
cage_cre_reduced <- lapply(cage_cre, function(gr) {
  mcols(gr) <- mcols(gr)[, keep_cols, drop = FALSE]
  gr
})

padres_cage_overlap <- bind_rows(
  lapply(names(cage_cre_reduced), function(stg) {
    gr <- cage_cre_reduced[[stg]]
    mcols(gr)$stage <- stg
    as.data.frame(gr)
  })
)
write_tsv(padres_cage_overlap,
          table_path("sup_figure_3_padres_cage_overlap.tsv"))

# --- Ensembl-vs-CAGE active-TSS panel ----------------------------------------

ensembl_panel_df <- padres %>%
  lapply(function(x) {
    x$transcript <- x %over% promoters(txdb_carp)
    x
  }) %>%
  {
    mapply(function(x, y) {
      x$cage <- x %over% y
      x
    }, ., cage_tcs)
  } %>%
  bind_ranges(.id = "stage") %>%
  mutate(Ensembl = if_else(transcript, "Supported", "Not supported"),
         cage    = if_else(cage,       "Supported", "Not supported")) %>%
  filter(str_detect(name, "TssA")) %>%
  as.data.frame() %>%
  select(Ensembl, transcript, cage, stage) %>%
  mutate(stage = factor(str_remove(stage, "_10$"), levels = STAGES))

write_tsv(ensembl_panel_df,
          table_path("sup_figure_3_ensembl_vs_cage.tsv"))

pdf(figure_path("sup_figure_3_ensembl_vs_cage.pdf"),
    height = 3, width = 5)
print(
  ggplot(ensembl_panel_df, aes(Ensembl, fill = cage)) +
    geom_bar(position = "stack") +
    theme_classic() +
    facet_grid(stage ~ .) +
    theme(strip.text.y = element_text(angle = 0, hjust = 0),
          strip.background = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "Supported by Ensembl transcript",
         y = "Number of Active TSS", fill = "Supported by CAGE") +
    coord_flip() +
    scale_fill_manual(values = c(Supported = "salmon",
                                 `Not supported` = "gray"))
)
dev.off()

print_session_info()
