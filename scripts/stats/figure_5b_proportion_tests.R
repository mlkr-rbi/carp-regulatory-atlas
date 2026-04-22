#######################################################################################
#     Figure 5b - per-category two-proportion tests (subgenome A vs subgenome B)        #
#######################################################################################
# For each conservation category, compares the proportion of peaks in subgenome
# A vs subgenome B via `prop.test` (two-proportion z-test, no continuity
# correction). Reproduces the three-line result in Results §Fig 5b:
#   - Orthologous and homeologous: +2.2 pp A > B
#   - Orthologous PADREs:          +1.8 pp B > A
#   - Orthologous regions:         +1.1 pp B > A
#
# Inputs:
#   - results/tables/figure_5b_bar_chart.tsv (written by figure_5.R)
#     or, if not present, the cached Figure5_bar_chart.tsv at the repo root.
#
# Output:
#   - results/tables/stats_figure_5b_proportion_tests.tsv
#     with one row per category: category, pct_A, pct_B, diff_pp, direction,
#     statistic, p_value, ci_low, ci_high.
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()

live <- table_path("figure_5b_bar_chart.tsv")
cached <- resolve_input(params$inputs$cached_figure5b_bar_chart)
input_tsv <- if (file.exists(live)) live else cached
message("Reading counts from: ", input_tsv)

bar <- read_tsv(input_tsv, show_col_types = FALSE)

totals <- bar %>%
  group_by(subgenome) %>%
  summarise(total = sum(count), .groups = "drop")

nA <- totals$total[totals$subgenome == "A"]
nB <- totals$total[totals$subgenome == "B"]

wide <- bar %>%
  dplyr::select(subgenome, category, count) %>%
  pivot_wider(names_from = subgenome, values_from = count, values_fill = 0)

rows <- lapply(seq_len(nrow(wide)), function(i) {
  cat_name <- wide$category[i]
  kA <- wide$A[i]; kB <- wide$B[i]
  pt <- prop.test(c(kA, kB), c(nA, nB), correct = FALSE)
  pct_A <- kA / nA * 100
  pct_B <- kB / nB * 100
  diff_pp <- pct_A - pct_B
  direction <- if (diff_pp > 0) "A > B" else "B > A"
  tibble(category  = cat_name,
         count_A   = kA, count_B = kB,
         pct_A     = pct_A, pct_B = pct_B,
         diff_pp   = diff_pp,
         direction = direction,
         statistic = unname(pt$statistic),
         p_value   = pt$p.value,
         ci_low    = unname(pt$conf.int[1]),
         ci_high   = unname(pt$conf.int[2]))
})

out <- bind_rows(rows)

cat("Per-category two-proportion tests (prop.test, correct = FALSE):\n")
print(out)

write_tsv(out, table_path("stats_figure_5b_proportion_tests.tsv"))

print_session_info()
