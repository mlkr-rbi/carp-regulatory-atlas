#######################################################################################
#              Supplementary tables - assemble Excel workbooks per figure              #
#######################################################################################
# Builds one formatted .xlsx per figure from the statistics tables written by the
# scripts in scripts/stats/, plus a "notes" sheet describing every column.
# Files are named by figure; final Supplementary Table numbers are assigned in the
# manuscript (order of first citation).
#
# Run after the corresponding stats scripts:
#   Rscript scripts/stats/figure_4b_chisquared.R
#   Rscript scripts/stats/figure_4e_jsd_permutation.R
#   Rscript scripts/stats/figure_4f_binomial_glm.R
#   Rscript scripts/stats/figure_5b_chisquared.R
#   Rscript scripts/stats/figure_5b_proportion_tests.R
#
# Inputs:
#   - results/tables/stats_figure_4b_*.tsv, stats_figure_4e_jsd_permutation.tsv,
#     stats_figure_4e_jsd_enh_vs_tss.tsv,
#     stats_figure_4f_binomial_glm.tsv, stats_figure_5b_*.tsv
#   - results/tables/figure_4f_homeologous_totals.tsv (written by figure_4.R)
#   - params$inputs$mirror_enh_rds, mirror_tss_rds (exact counts of
#     subgenome-specific elements for the Figure 4f counts sheet)
#
# Outputs (results/tables/):
#   - supp_table_figure_4b.xlsx   chi_squared, proportion_tests, notes
#   - supp_table_figure_4e.xlsx   jsd_permutation, enh_vs_tss, notes
#   - supp_table_figure_4f.xlsx   glm, counts, notes
#   - supp_table_figure_5b.xlsx   chi_squared, proportion_tests, notes
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(openxlsx)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()

read_stats <- function(name) {
  path <- table_path(name)
  if (!file.exists(path)) {
    stop("Missing ", path, " - run the corresponding script in scripts/stats/ first.")
  }
  read_tsv(path, show_col_types = FALSE)
}

STAGE_NOTE <- paste("Stages: LB, late blastula; GA, gastrula; ES, MS, LS, early, mid",
                    "and late segmentation; PH, prehatching.")

# --- Workbook writer ----------------------------------------------------------
# sheets: named list of data frames. formats: per-sheet named list mapping
# column name -> Excel number format. notes: two-column data frame.
write_workbook <- function(file, sheets, formats, notes) {
  wb <- createWorkbook()
  header <- createStyle(textDecoration = "bold", border = "bottom")
  for (nm in names(sheets)) {
    df <- sheets[[nm]]
    addWorksheet(wb, nm)
    writeData(wb, nm, df, headerStyle = header)
    for (col in names(formats[[nm]])) {
      j <- match(col, names(df))
      if (is.na(j)) stop("Format given for unknown column ", col, " in ", nm)
      addStyle(wb, nm, createStyle(numFmt = formats[[nm]][[col]]),
               rows = seq_len(nrow(df)) + 1, cols = j, gridExpand = TRUE)
    }
    setColWidths(wb, nm, cols = seq_along(df), widths = "auto")
    freezePane(wb, nm, firstRow = TRUE)
  }
  addWorksheet(wb, "notes")
  writeData(wb, "notes", notes, headerStyle = header)
  setColWidths(wb, "notes", cols = 1:2, widths = c(22, 110))
  saveWorkbook(wb, table_path(file), overwrite = TRUE)
  message("Wrote ", table_path(file))
}

P   <- "0.00E+00"   # p-values
D4  <- "0.0000"
D3  <- "0.000"
D2  <- "0.00"
D1  <- "0.0"
INT <- "#,##0"

# Shared column layout for the two-proportion test sheets (4b and 5b).
# The rows partition all PADREs of each subgenome, so the column sums are the
# subgenome totals the percentages are computed from.
proportion_sheet <- function(df, label_col) {
  df %>%
    transmute(!!label_col := .data[[names(df)[1]]],
              count_A, N_total_A = sum(count_A),
              count_B, N_total_B = sum(count_B),
              pct_A, pct_B,
              diff_pp,
              diff_ci_low_pp  = ci_low * 100,
              diff_ci_high_pp = ci_high * 100,
              chi_squared = statistic,
              p_value, p_adj_holm)
}
proportion_formats <- list(count_A = INT, N_total_A = INT, count_B = INT,
                           N_total_B = INT, pct_A = D2, pct_B = D2,
                           diff_pp = D2, diff_ci_low_pp = D2, diff_ci_high_pp = D2,
                           chi_squared = D2, p_value = P, p_adj_holm = P)
chisq_sheet <- function(df) {
  df %>% transmute(chi_squared = statistic, df, p_value, cramers_v, n, method)
}
chisq_formats <- list(chi_squared = D2, p_value = P, cramers_v = D4, n = INT)

proportion_notes <- function(unit, label_col) tribble(
  ~column, ~description,
  label_col, paste0(unit, "."),
  "count_A / count_B", paste0("Number of PADREs in the ", tolower(unit),
                              " in subgenome A / B."),
  "N_total_A / N_total_B", "Total number of PADREs in subgenome A / B (sum over all rows).",
  "pct_A / pct_B", "count_A / N_total_A x 100 and count_B / N_total_B x 100.",
  "diff_pp", "pct_A - pct_B, in percentage points (positive: higher in A).",
  "diff_ci_low_pp / diff_ci_high_pp", "95% confidence interval of diff_pp.",
  "chi_squared", "Test statistic of the two-proportion test (prop.test, no continuity correction, two-sided).",
  "p_value", "Unadjusted p-value of the two-proportion test.",
  "p_adj_holm", "p-value adjusted with the Holm method across all rows of this sheet.",
  "chi_squared sheet", paste("Pearson chi-squared test of independence on the subgenome x",
                             tolower(unit), "contingency table; Cramer's V as effect size.")
)

# --- Figure 4b --------------------------------------------------------------
write_workbook(
  "supp_table_figure_4b.xlsx",
  sheets = list(
    chi_squared      = chisq_sheet(read_stats("stats_figure_4b_chisquared.tsv")),
    proportion_tests = proportion_sheet(read_stats("stats_figure_4b_proportion_tests.tsv"),
                                        "group")),
  formats = list(chi_squared = chisq_formats, proportion_tests = proportion_formats),
  notes = bind_rows(
    tibble(column = "Figure 4b",
           description = paste("Distribution of PADREs across homeology groups (homeologous",
                               "PADREs, homeologous regions, singleton PADREs) in subgenome A vs B.")),
    proportion_notes("Homeology group", "group")))

# --- Figure 5b (Figure 6b in the manuscript) ----------------------------------
# Category names as used in the manuscript; names on the left are those written
# by figure_5.R.
category_names <- c(
  "Orthologous and homeologous PADREs" = "Pan-orthologous PADREs",
  "Orthologous PADREs"                 = "Sub-orthologous PADREs",
  "Orthologous regions"                = "Carp-detected PADREs",
  "Non-orthologous PADREs"             = "Lineage-specific PADREs")
prop_5b <- read_stats("stats_figure_5b_proportion_tests.tsv")
stopifnot(all(prop_5b$category %in% names(category_names)))
prop_5b <- prop_5b %>% mutate(category = unname(category_names[category]))

write_workbook(
  "supp_table_figure_5b.xlsx",
  sheets = list(
    chi_squared      = chisq_sheet(read_stats("stats_figure_5b_chisquared.tsv")),
    proportion_tests = proportion_sheet(prop_5b, "category")),
  formats = list(chi_squared = chisq_formats, proportion_tests = proportion_formats),
  notes = bind_rows(
    tibble(column = "Figure 6b",
           description = paste("Distribution of PADREs across conservation categories",
                               "(pan-orthologous, sub-orthologous, carp-detected and",
                               "lineage-specific PADREs) in subgenome A vs B.")),
    proportion_notes("Conservation category", "category"),
    tibble(column = "category names",
           description = paste0("Names in the analysis code (figure_5.R): ",
                                paste0(names(category_names), " = ", category_names,
                                       collapse = "; "), "."))))

# --- Figure 4e --------------------------------------------------------------
jsd <- read_stats("stats_figure_4e_jsd_permutation.tsv")
n_perm <- unique(jsd$n_perm)
jsd_sheet <- jsd %>%
  transmute(stage,
            element = recode(element, enh = "Enhancers", tss = "Promoters"),
            n_A, n_B,
            JSD_A = jsd_A, JSD_A_ci_low = jsd_A_ci_low, JSD_A_ci_high = jsd_A_ci_high,
            JSD_B = jsd_B, JSD_B_ci_low = jsd_B_ci_low, JSD_B_ci_high = jsd_B_ci_high,
            delta_B_minus_A, p_perm, p_adj_holm)
ev_sheet <- read_stats("stats_figure_4e_jsd_enh_vs_tss.tsv") %>%
  transmute(stage, subgenome, n_enh, n_tss,
            JSD_enh = jsd_enh, JSD_tss = jsd_tss,
            delta_enh_minus_tss, p_perm, p_adj_holm)
write_workbook(
  "supp_table_figure_4e.xlsx",
  sheets = list(jsd_permutation = jsd_sheet, enh_vs_tss = ev_sheet),
  formats = list(
    jsd_permutation = list(
      n_A = INT, n_B = INT,
      JSD_A = D4, JSD_A_ci_low = D4, JSD_A_ci_high = D4,
      JSD_B = D4, JSD_B_ci_low = D4, JSD_B_ci_high = D4,
      delta_B_minus_A = D4, p_perm = P, p_adj_holm = P),
    enh_vs_tss = list(
      n_enh = INT, n_tss = INT, JSD_enh = D4, JSD_tss = D4,
      delta_enh_minus_tss = D4, p_perm = P, p_adj_holm = P)),
  notes = tribble(
    ~column, ~description,
    "Figure 4e", paste("Jensen-Shannon divergence (JSD, log2) between the accessibility of",
                       "active PADREs and of their homeologous regions in the other subgenome,",
                       "per stage, element type and subgenome."),
    "stage", STAGE_NOTE,
    "element", paste("Enhancers: PADREs in ChromHMM state EnhA; promoters: TssA1 or TssA2,",
                     "at that stage. All active PADREs with a homeologous region are included",
                     "(no accessibility filter)."),
    "n_A / n_B", "Number of PADRE-homeologous region pairs in subgenome A / B.",
    "JSD_A / JSD_B", "JSD between PADRE and homeologous-region accessibility (length-normalised counts).",
    "*_ci_low / *_ci_high", "95% bootstrap confidence interval (2,000 resamples of PADRE-homeologous region pairs).",
    "delta_B_minus_A", "JSD_B - JSD_A (positive: subgenome B PADREs diverge more from their homeologs).",
    "p_perm", paste0("Two-sided permutation p-value: A/B labels of PADRE-homeologous region pairs ",
                     "permuted ", format(n_perm, big.mark = ","), " times keeping group sizes; ",
                     "p = (1 + #|delta_perm| >= |delta_obs|) / (n + 1)."),
    "p_adj_holm", "p_perm adjusted with the Holm method across the 12 stage x element tests.",
    "enh_vs_tss sheet", paste("Enhancers vs promoters within each stage and subgenome. JSD_enh /",
                              "JSD_tss as JSD_A / JSD_B in the jsd_permutation sheet (CIs there)."),
    "n_enh / n_tss", "Number of enhancer / promoter PADRE-homeologous region pairs.",
    "delta_enh_minus_tss", "JSD_enh - JSD_tss (positive: enhancers diverge more from their homeologs).",
    "p_perm (enh_vs_tss)", paste0("Two-sided permutation p-value: enhancer/promoter labels of the pairs ",
                                  "permuted ", format(n_perm, big.mark = ","), " times within stage and ",
                                  "subgenome, keeping group sizes."),
    "p_adj_holm (enh_vs_tss)", "p_perm adjusted with the Holm method across the 12 stage x subgenome tests."))

# --- Figure 4f --------------------------------------------------------------
glm <- read_stats("stats_figure_4f_binomial_glm.tsv")

stage_abbr <- c("01_Late_blastula" = "LB", "02_Gastrula" = "GA",
                "03_Early_segmentation" = "ES", "04_Mid_segmentation" = "MS",
                "05_Late_segmentation" = "LS", "06_Prehatching" = "PH")
count_specific <- function(path, element) {
  readRDS(path) %>%
    group_by(stage, subgenome) %>%
    summarise(N_total = n(),
              N_specific = sum(category == "Less accessible chrom"),
              .groups = "drop") %>%
    mutate(element = element)
}
counts <- bind_rows(
  count_specific(resolve_input(params$inputs$mirror_enh_rds), "Enhancers"),
  count_specific(resolve_input(params$inputs$mirror_tss_rds), "Promoters")) %>%
  mutate(stage = factor(unname(stage_abbr[stage]), levels = unname(stage_abbr)),
         element = factor(element, levels = c("Enhancers", "Promoters")),
         pct_specific = N_specific / N_total * 100) %>%
  arrange(element, stage, subgenome) %>%
  select(element, stage, subgenome, N_total, N_specific, pct_specific)

# Must agree with the table plotted in Figure 4f.
totals <- read_stats("figure_4f_homeologous_totals.tsv") %>%
  mutate(element = recode(feature, TSS = "Promoters"))
chk <- counts %>%
  mutate(stage = as.character(stage), element = as.character(element)) %>%
  inner_join(totals, by = c("stage", "subgenome", "element"))
stopifnot(nrow(chk) == nrow(counts),
          all(chk$N_total.x == chk$N_total.y),
          all(round(chk$pct_specific, 1) == chk$perc))

write_workbook(
  "supp_table_figure_4f.xlsx",
  sheets = list(
    glm    = glm %>% transmute(term, estimate, bootstrap_se = boot_se,
                               ci_low_95 = ci_low, ci_high_95 = ci_high,
                               bootstrap_p = boot_p),
    counts = counts),
  formats = list(
    glm    = list(estimate = D4, bootstrap_se = D4, ci_low_95 = D4, ci_high_95 = D4,
                  bootstrap_p = D4),
    counts = list(N_total = INT, N_specific = INT, pct_specific = D2)),
  notes = tribble(
    ~column, ~description,
    "Figure 4f", paste("Proportion of subgenome-specific homeologous PADREs across development,",
                       "modelled with a binomial GLM: cbind(specific, non-specific) ~",
                       "stage_num * subgenome * element_type (logit link)."),
    "glm: term", paste("Model coefficients. Reference levels: subgenome A, enhancers;",
                       "stage_num = 1 (LB) to 6 (PH). Terms without feature_typeTSS describe",
                       "enhancers; promoter effects are the sum of the enhancer term and its",
                       "feature_typeTSS interaction."),
    "glm: estimate", "Coefficient on the log-odds scale.",
    "glm: bootstrap_se / ci_*_95", paste("Standard error and 95% percentile interval from 10,000",
                                         "parametric (binomial) bootstrap replicates."),
    "glm: bootstrap_p", paste("Two-sided bootstrap p-value. 0 means no replicate crossed zero",
                              "(p < 0.0002 with 10,000 replicates)."),
    "counts: element", paste("Enhancers: PADREs in ChromHMM state EnhA; promoters: TssA1 or",
                             "TssA2, at that stage."),
    "counts: stage", STAGE_NOTE,
    "counts: N_total", paste("Active PADREs with a homeologous region that passed the edgeR",
                             "accessibility filter (filterByExpr, min.count = 5) in the",
                             "PADRE vs homeologous region comparison at that stage."),
    "counts: N_specific", paste("Subgenome-specific PADREs: homeologous region significantly",
                                "less accessible (edgeR LRT, FDR <= 0.05, log2FC <= -2)."),
    "counts: pct_specific", "N_specific / N_total x 100 (plotted in Figure 4f)."))

print_session_info()
