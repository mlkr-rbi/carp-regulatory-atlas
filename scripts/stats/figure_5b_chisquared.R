#######################################################################################
#           Figure 5b - χ² test + Cramér's V on subgenome × category                    #
#######################################################################################
# Manuscript Results §Fig 5b reports a χ² test over the 2 × 4 contingency of
# subgenome (A/B) × conservation category (Orthologous and homeologous /
# Orthologous PADREs / Orthologous regions / Non-orthologous PADREs), with
# χ² = 296.8, df = 3, p < 2.2e-16, Cramér's V = 0.034.
#
# Inputs:
#   - results/tables/figure_5b_bar_chart.tsv (written by figure_5.R)
#     or, if not present, the cached Figure5_bar_chart.tsv in the repo root.
#
# Output:
#   - results/tables/stats_figure_5b_chisquared.tsv
#     (statistic, df, p.value, cramers_v, n)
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

tbl <- xtabs(count ~ subgenome + category, data = bar)
cat("Contingency table (subgenome × category):\n")
print(tbl)

chi <- chisq.test(tbl)
cat("\nχ² test:\n")
print(chi)

# Cramér's V = sqrt(χ² / (n * (min(rows, cols) - 1)))
n_total <- sum(tbl)
cramers_v <- sqrt(as.numeric(chi$statistic) / (n_total * (min(dim(tbl)) - 1)))
cat(sprintf("\nCramér's V = %.4f (n = %d)\n", cramers_v, n_total))

out <- tibble(statistic = as.numeric(chi$statistic),
              df        = as.numeric(chi$parameter),
              p_value   = chi$p.value,
              cramers_v = cramers_v,
              n         = n_total,
              method    = chi$method)
write_tsv(out, table_path("stats_figure_5b_chisquared.tsv"))

print_session_info()
