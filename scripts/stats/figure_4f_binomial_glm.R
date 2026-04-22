#######################################################################################
#          Figure 4f - joint binomial GLM with element-level bootstrap                 #
#######################################################################################
# Joint model:
#   cbind(specific, non_specific) ~ stage_num * subgenome * feature_type
# fit by logistic regression (binomial GLM) with an element-level parametric
# bootstrap (n = params$fig4f_bootstrap_iters) to get SEs, 95% CIs, and p-values.
# Reproduces the numbers reported in Results §Fig 4f of the manuscript.
#
# Inputs:
#   - results/tables/figure_4f_homeologous_totals.tsv (written by figure_4.R)
#     or, if that file doesn't exist, Figure4f_homeologous_PADREs_regions.tsv
#     shipped at the repo root.
#
# Outputs:
#   - stdout: human-readable summary (for review / capture to log)
#   - results/tables/stats_figure_4f_binomial_glm.tsv (all terms)
#
# Ported from Figure4f_glm_joint.R. The original script used hardcoded
# illustrative totals; this port reads the real per-stage counts written by
# figure_4.R (figure_4f_homeologous_totals.tsv).
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()
set.seed(params$params$random_seed)

n_boot <- params$params$fig4f_bootstrap_iters
if (is.null(n_boot)) n_boot <- 10000

# --- Input ------------------------------------------------------------------
live <- table_path("figure_4f_homeologous_totals.tsv")
cached <- resolve_input(params$inputs$cached_figure4f_homeologous)
input_tsv <- if (file.exists(live)) live else cached
message("Reading totals from: ", input_tsv)

raw <- read_tsv(input_tsv, show_col_types = FALSE)

stages <- raw$Stage
long <- bind_rows(
  data.frame(Stage = stages,
             stage_num = seq_along(stages),
             subgenome = "A", feature_type = "Enhancer",
             total = raw$Enh_A_total, pct = raw$Enh_A_pct),
  data.frame(Stage = stages,
             stage_num = seq_along(stages),
             subgenome = "B", feature_type = "Enhancer",
             total = raw$Enh_B_total, pct = raw$Enh_B_pct),
  data.frame(Stage = stages,
             stage_num = seq_along(stages),
             subgenome = "A", feature_type = "TSS",
             total = raw$TSS_A_total, pct = raw$TSS_A_pct),
  data.frame(Stage = stages,
             stage_num = seq_along(stages),
             subgenome = "B", feature_type = "TSS",
             total = raw$TSS_B_total, pct = raw$TSS_B_pct)) %>%
  mutate(Stage        = factor(Stage, levels = stages),
         subgenome    = factor(subgenome, levels = c("A", "B")),
         feature_type = factor(feature_type, levels = c("Enhancer", "TSS")),
         specific     = round(pct / 100 * total),
         non_specific = total - specific)

# --- Fit joint model --------------------------------------------------------
fit_joint <- glm(
  cbind(specific, non_specific) ~ stage_num * subgenome * feature_type,
  data = long, family = binomial)

obs_coefs <- coef(fit_joint)

cat("Observed joint-GLM coefficients:\n")
print(coef(summary(fit_joint)))

# --- Bootstrap --------------------------------------------------------------
cat(sprintf("\nElement-level bootstrap (n = %d)...\n", n_boot))

boot_coefs <- matrix(NA_real_, nrow = n_boot, ncol = length(obs_coefs),
                     dimnames = list(NULL, names(obs_coefs)))

for (b in seq_len(n_boot)) {
  long_b <- long
  long_b$specific <- rbinom(nrow(long_b),
                            size = long_b$total,
                            prob = long_b$specific / long_b$total)
  long_b$non_specific <- long_b$total - long_b$specific
  fit_b <- glm(
    cbind(specific, non_specific) ~ stage_num * subgenome * feature_type,
    data = long_b, family = binomial)
  boot_coefs[b, ] <- coef(fit_b)
}

# --- Assemble and save term-level summary -----------------------------------
term_rows <- lapply(names(obs_coefs), function(nm) {
  vals <- boot_coefs[, nm]
  ci <- unname(quantile(vals, c(0.025, 0.975)))
  p  <- 2 * min(mean(vals >= 0), mean(vals <= 0))
  data.frame(term = nm,
             estimate = unname(obs_coefs[nm]),
             boot_se  = sd(vals),
             ci_low   = ci[1], ci_high = ci[2],
             boot_p   = p)
})
term_summary <- bind_rows(term_rows)

write_tsv(term_summary, table_path("stats_figure_4f_binomial_glm.tsv"))

cat("\n")
cat(sprintf("%-45s  %9s  %8s  %19s  %s\n",
            "Term", "Observed", "Boot SE", "95% CI", "p"))
cat(strrep("-", 100), "\n", sep = "")
for (i in seq_len(nrow(term_summary))) {
  r <- term_summary[i, ]
  cat(sprintf("%-45s  %9.4f  %8.4f  [%7.4f, %7.4f]  %.6f\n",
              r$term, r$estimate, r$boot_se, r$ci_low, r$ci_high, r$boot_p))
}

# --- Three-way interaction summary ------------------------------------------
key_idx <- grep("stage_num.*subgenome.*feature_type", names(obs_coefs))
if (length(key_idx) == 1) {
  key_term <- names(obs_coefs)[key_idx]
  key_vals <- boot_coefs[, key_term]
  key_ci   <- quantile(key_vals, c(0.025, 0.975))
  key_p    <- 2 * min(mean(key_vals >= 0), mean(key_vals <= 0))

  cat("\n")
  cat("Three-way interaction: ", key_term, "\n")
  cat(sprintf("  Observed:       %.4f\n", obs_coefs[key_term]))
  cat(sprintf("  Bootstrap SE:   %.4f\n", sd(key_vals)))
  cat(sprintf("  Bootstrap 95%% CI: [%.4f, %.4f]\n", key_ci[1], key_ci[2]))
  cat(sprintf("  Bootstrap p:    %.6f\n", key_p))
}

print_session_info()
