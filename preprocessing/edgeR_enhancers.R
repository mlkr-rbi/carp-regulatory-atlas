#######################################################################################
#                edgeR differential accessibility - enhancer PADREs                   #
#######################################################################################
# Joint peak-vs-projection edgeR LRT per stage for PADREs labelled EnhA, producing
# the two intermediates that figure_4.R and sup_figure_4.R depend on:
#   - data/_cache/res_all_enh.RData   (per-stage topTags tables)
#   - data/_cache/mirror_data_enh.rds (flat data frame with FDR/logFC category
#                                      and subgenome join used by Fig 4f)
#
# Ported from DE/edgeR_enh_v3.r. The trailing "subgenome mirror" block of the
# source (lines 411-508) is dropped: it references an undefined `enh_de` object
# and crashes on end-to-end runs. The subgenome mirror data is reconstructed
# downstream from mirror_data_enh.rds.
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(edgeR)
  library(patchwork)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()
set.seed(params$params$random_seed)

FDR  <- params$params$fdr_threshold
LFC2 <- params$params$lfc_threshold * 2

# --- Inputs ------------------------------------------------------------------
peaks <- read_tsv(resolve_input(params$inputs$consensus_peak_counts),
                  comment = "#", show_col_types = FALSE)
projections <- read_tsv(resolve_input(params$inputs$padres_proj_counts),
                        comment = "#", show_col_types = FALSE)

env_padres <- new.env()
load(resolve_input(params$inputs$padres_classes_rdata), envir = env_padres)
padres <- env_padres$padres

# --- Enumerated-stage renaming (matches legacy column order) ------------------
enumerated_stages_peaks <- paste0(
  c("06_", "04_", "01_", "03_", "04_", "02_",
    "05_", "03_", "05_", "02_", "06_", "02_",
    "01_", "03_", "05_", "06_", "04_", "01_"),
  str_remove(basename(colnames(peaks)[7:24]), ".mLb.clN.bam"))

enumerated_stages_proj <- paste0(
  c("02_", rep("03_", 3), rep("02_", 2),
    rep(c("01_", "05_", "04_", "06_"), each = 3)),
  str_remove(basename(colnames(projections)[7:24]), ".mLb.clN.sorted.bam"))

colnames(peaks)[7:24]       <- enumerated_stages_peaks
colnames(projections)[7:24] <- enumerated_stages_proj

peaks <- peaks %>%
  relocate(c(colnames(peaks)[1:6], sort(enumerated_stages_peaks))) %>%
  as.data.frame() %>%
  mutate(id = paste0("peak_", str_remove(Geneid, "Interval_")))
rownames(peaks) <- peaks$id

projections <- projections %>%
  relocate(c(colnames(projections)[1:6], sort(enumerated_stages_proj))) %>%
  as.data.frame() %>%
  mutate(id = paste0("proj_", str_remove(Geneid, "Interval_")))
rownames(projections) <- projections$id

peaks <- peaks %>% filter(Geneid %in% projections$Geneid)

names(padres) <- c("01_Late_blastula", "03_Early_segmentation",
                   "05_Late_segmentation", "04_Mid_segmentation",
                   "06_Prehatching", "02_Gastrula")

# --- Per-stage edgeR LRT ------------------------------------------------------
fig_dir <- .results_dir("figures")

run_edger_stage <- function(stage_name) {
  padres_stage <- padres[[stage_name]] %>%
    as.data.frame() %>%
    dplyr::select(Geneid, name) %>%
    filter(name == "EnhA")

  projections_stage <- projections %>%
    filter(Geneid %in% padres_stage$Geneid)
  peaks_stage <- peaks %>%
    filter(Geneid %in% projections_stage$Geneid)

  rownames(peaks_stage)       <- peaks_stage$Geneid
  rownames(projections_stage) <- projections_stage$Geneid

  peak_cols <- peaks_stage[, str_detect(colnames(peaks_stage), stage_name)]
  proj_cols <- projections_stage[, str_detect(colnames(projections_stage), stage_name)]

  peak_cols <- peak_cols %>% dplyr::rename_with(~ paste0(.x, "_peak"))
  proj_cols <- proj_cols %>% dplyr::rename_with(~ paste0(.x, "_proj"))

  proj_cols <- proj_cols[rownames(peak_cols), ]
  counts <- cbind(peak_cols, proj_cols)

  coldata <- data.frame(id = colnames(counts)) %>%
    mutate(replicate = dplyr::case_when(
             str_detect(id, "R1") ~ "R1",
             str_detect(id, "R2") ~ "R2",
             str_detect(id, "R3") ~ "R3"),
           replicate = factor(replicate),
           class = dplyr::case_when(
             str_detect(id, "peak") ~ "peak",
             str_detect(id, "proj") ~ "projection"),
           class = factor(class, levels = c("peak", "projection")))
  rownames(coldata) <- coldata$id

  y <- DGEList(counts = counts)
  design <- model.matrix(~ replicate + class, data = coldata)
  keep <- filterByExpr(y, group = coldata$class, min.count = 5)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)

  pdf(file.path(fig_dir, sprintf("edgeR_enh_MDS_%s.pdf", stage_name)),
      height = 5, width = 7)
  plotMDS(y, cex = 0.5); dev.off()

  y <- estimateDisp(y, design)

  pdf(file.path(fig_dir, sprintf("edgeR_enh_Dispersion_%s.pdf", stage_name)),
      height = 5, width = 7)
  plotBCV(y); dev.off()

  fit <- glmFit(y, design)
  lrt <- glmLRT(fit)

  pdf(file.path(fig_dir, sprintf("edgeR_enh_MAplot_%s.pdf", stage_name)),
      height = 5, width = 7)
  plotMD(lrt, cex = 0.3, main = sprintf("MA plot Enh %s", stage_name))
  abline(h = c(-LFC2, LFC2), col = "black", lty = "dashed")
  dev.off()

  topTags(lrt, n = Inf)$table
}

res_all_enh <- lapply(names(padres), run_edger_stage)
names(res_all_enh) <- names(padres)

save(res_all_enh, file = file.path(.cache_dir(), "res_all_enh.RData"))

# --- Mirror data (flat DF with category + subgenome) --------------------------
categorise <- function(fdr, lfc) {
  dplyr::case_when(
    fdr <= FDR & lfc <= -LFC2 ~ "Less accessible chrom",
    fdr <= FDR & lfc >=  LFC2 ~ "More accressible chrom",
    TRUE                      ~ "NotSigDif")
}

subgenome_info <- padres[[1]] %>%
  as.data.frame() %>%
  dplyr::select(Geneid, subgenome)

mirror_data_enh <- do.call(rbind, res_all_enh) %>%
  mutate(stage    = gsub("\\..*$", "", rownames(.)),
         Geneid   = gsub(".*\\.", "", rownames(.)),
         category = categorise(FDR, logFC)) %>%
  left_join(subgenome_info, by = "Geneid")

saveRDS(mirror_data_enh, file = file.path(.cache_dir(), "mirror_data_enh.rds"))

# --- Aggregate bar plot -------------------------------------------------------
t_res_all <- lapply(names(padres), function(stage_name) {
  x <- res_all_enh[[stage_name]] %>%
    as.data.frame() %>%
    mutate(category = categorise(FDR, logFC))
  t1 <- as.data.frame(table(x$category)) %>% dplyr::rename(significance = Var1)
  t1 %>%
    mutate(total_sum = sum(Freq)) %>%
    mutate(perc = round(Freq / total_sum * 100, 1),
           label = paste0(Freq, "(", perc, "%)"),
           stage = stage_name) %>%
    dplyr::select(stage, significance, Freq, perc, label)
}) %>% bind_rows() %>% arrange(stage)

write_tsv(t_res_all, table_path("edgeR_enh_category_totals.tsv"))

paper_colors <- c("#1F78B4", "#33A02C", "#FF7F00")

pdf(file.path(fig_dir, "edgeR_enh_barplot_results.pdf"),
    height = 5, width = 7)
print(
  ggplot(t_res_all, aes(x = stage, y = Freq,
                        fill = significance, label = label)) +
    geom_bar(stat = "identity") +
    labs(title = "DE enhancers across stages (edgeR)",
         x = "Stage", y = "Peaks") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_fill_manual(values = paper_colors) +
    geom_text(size = 3, position = position_stack(vjust = 0.5))
)
dev.off()

# --- Mirror bar plot (total vs % less accessible) -----------------------------
n_plot <- t_res_all %>%
  group_by(stage) %>%
  summarise(N = sum(Freq), .groups = "drop")

less_acces <- t_res_all %>%
  filter(significance == "Less accessible chrom") %>%
  dplyr::select(stage, perc)

levels_order <- rev(unique(n_plot$stage))
n_plot$stage     <- factor(n_plot$stage, levels = levels_order)
less_acces$stage <- factor(less_acces$stage, levels = levels_order)
n_plot$N <- -n_plot$N

mirror_pal <- c("#A6CEE3", "#B2DF8A", "#FB9A99",
                "#FF7F00", "#6A3D9A", "#CAB2D6")

p1 <- ggplot(n_plot, aes(x = stage, y = N, fill = stage)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_y_continuous(labels = abs) +
  theme_minimal() +
  theme(axis.title.y = element_blank(),
        axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none",
        plot.title = element_text(size = 7)) +
  labs(title = "N projected enhancers") +
  scale_fill_manual(values = mirror_pal)

p2 <- ggplot(less_acces, aes(x = stage, y = perc, fill = stage)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_minimal() +
  theme(axis.title.y = element_blank(),
        axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none",
        plot.title = element_text(size = 7)) +
  labs(title = "% projected enhancers with less accessible chromatin", y = "%") +
  scale_fill_manual(values = mirror_pal)

label_df <- data.frame(stage = factor(levels_order, levels = levels_order),
                       dummy = 1)
label_plot <- ggplot(label_df, aes(x = stage, y = dummy)) +
  geom_blank() + coord_flip() + theme_minimal() +
  scale_y_continuous(limits = c(0, 2)) +
  theme(panel.grid = element_blank(),
        axis.title = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks  = element_blank(),
        axis.text.y = element_text(size = 8, hjust = 0.5))

pdf(file.path(fig_dir, "edgeR_enh_mirror_barplots.pdf"),
    height = 7, width = 9)
print((p1 + label_plot + p2) +
        plot_layout(ncol = 3, widths = c(1, 0.001, 1)))
dev.off()

print_session_info()
