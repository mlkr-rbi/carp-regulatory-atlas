#######################################################################################
#      Figure 4e with statistics - JSD lineplot, bootstrap CIs and test results       #
#######################################################################################
# Same plot as figure_4e_jsd.pdf (figure_4.R), drawn from the statistics tables so
# the figure, the supplementary table and the text come from one run:
#   - points / lines: JSD between PADREs and their homeologous regions
#   - error bars:     95% bootstrap CIs (2,000 resamples of PADRE-projection pairs)
#   - rows above:     Holm-adjusted two-sided permutation tests
#                       "enh: A vs B", "tss: A vs B"     (A vs B, per element type)
#                       "A: enh vs tss", "B: enh vs tss" (per subgenome)
#                     *** p < 0.001, ** p < 0.01, * p < 0.05, ns otherwise.
#
# Run after:
#   Rscript scripts/stats/figure_4e_jsd_permutation.R
#
# Inputs:
#   - results/tables/stats_figure_4e_jsd_permutation.tsv
#   - results/tables/stats_figure_4e_jsd_enh_vs_tss.tsv
#
# Outputs:
#   - results/figures/figure_4e_jsd_stats.pdf         (no legend)
#   - results/figures/figure_4e_jsd_stats_legend.pdf  (with legend)
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

source(here::here("scripts", "_helpers.R"))

read_stats <- function(name) {
  path <- table_path(name)
  if (!file.exists(path)) {
    stop("Missing ", path, " - run scripts/stats/figure_4e_jsd_permutation.R first.")
  }
  read_tsv(path, show_col_types = FALSE)
}

STAGES <- c("LB", "GA", "ES", "MS", "LS", "PH")
stars <- function(p) cut(p, c(-Inf, 0.001, 0.01, 0.05, Inf),
                         labels = c("***", "**", "*", "ns"))

ab <- read_stats("stats_figure_4e_jsd_permutation.tsv")
ev <- read_stats("stats_figure_4e_jsd_enh_vs_tss.tsv")

# Long table of JSD + CI per stage x subgenome x element
jsd_long <- bind_rows(
  ab %>% transmute(stage, PADRE = element, subgenome = "A",
                   value = jsd_A, lo = jsd_A_ci_low, hi = jsd_A_ci_high),
  ab %>% transmute(stage, PADRE = element, subgenome = "B",
                   value = jsd_B, lo = jsd_B_ci_low, hi = jsd_B_ci_high)) %>%
  mutate(stage = factor(stage, levels = STAGES),
         subgenome_padre = paste0(subgenome, "_", PADRE))

# Annotation rows
row_levels <- c("enh: A vs B", "tss: A vs B", "A: enh vs tss", "B: enh vs tss")
ann <- bind_rows(
  ab %>% transmute(stage, row = paste0(element, ": A vs B"), p = p_adj_holm),
  ev %>% transmute(stage, row = paste0(subgenome, ": enh vs tss"), p = p_adj_holm)) %>%
  mutate(stage = factor(stage, levels = STAGES),
         row   = factor(row, levels = rev(row_levels)),
         label = stars(p))

ann_plot <- ggplot(ann, aes(stage, row, label = label)) +
  geom_text(size = 2.6) +
  theme_void() +
  theme(axis.text.y = element_text(size = 7, hjust = 1),
        plot.title  = element_text(size = 9)) +
  labs(title = "JSD between peaks and projections across stages")

line_plot <- function(with_legend) {
  ggplot(jsd_long, aes(stage, value, group = subgenome_padre,
                       colour = subgenome, linetype = PADRE)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, linewidth = 0.4,
                  linetype = "solid") +
    geom_line(linewidth = 1.5) +
    geom_point(size = 2) +
    scale_color_manual(values = c(A = "#9b7cb5", B = "#69b3a2"), name = "Subgenome") +
    theme_classic() +
    theme(axis.ticks.x = element_line(),
          axis.ticks.y = element_line(),
          legend.position = if (with_legend) "right" else "none") +
    labs(x = NULL, y = NULL) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, max(jsd_long$hi) * 1.05))
}

for (with_legend in c(FALSE, TRUE)) {
  out <- if (with_legend) "figure_4e_jsd_stats_legend.pdf" else "figure_4e_jsd_stats.pdf"
  pdf(figure_path(out), height = 3.8, width = if (with_legend) 5.2 else 4.417)
  print((ann_plot / line_plot(with_legend)) + plot_layout(heights = c(1, 3.2)))
  dev.off()
  message("Wrote ", figure_path(out))
}

print_session_info()
