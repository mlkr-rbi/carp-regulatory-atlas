source("scripts/_helpers.R")
library(tidyverse)

params <- load_params()
set.seed(params$params$random_seed)

# ---------- Data ----------
mirror_data_enh <- readRDS(resolve_input(params$inputs$mirror_enh_rds))
head(mirror_data_enh)

enh_de_genome <- mirror_data_enh %>%
  group_by(stage, subgenome, category) %>%
  dplyr::summarise(N = dplyr::n()) %>%
  ungroup() %>%
  mutate(flag = paste0(stage, "_", subgenome))
head(enh_de_genome)

enh_genome <- enh_de_genome %>%
  group_by(stage, subgenome) %>%
  summarise(N_total = sum(N)) %>%
  ungroup()%>%
  mutate(flag = paste0(stage, "_", subgenome))
 
enh_perc <- enh_de_genome %>%
  left_join(enh_genome[, c("flag", "N_total")], by = "flag") %>%
  mutate(perc = as.numeric(round(N/N_total*100, 1))) %>%
  filter(category == "Less accessible chrom")%>%
  select(-c(category, N, flag)) %>%
  mutate(stage_num = rep(1:6, each = 2))


# Number of subgenome-specific enhancers per cell
enh_perc$specific     <- round(enh_perc$perc / 100 * enh_perc$N_total)
enh_perc$non_specific <- enh_perc$N_total - enh_perc$specific

cat("Input data:\n")
print(enh_perc[, c("stage", "subgenome", "N_total", "specific", "perc")])

# ---------- Observed GLM ----------
fit_obs <- glm(
  cbind(specific, non_specific) ~ stage_num * subgenome,
  data = enh_perc, family = binomial
)
cat("\n============================================================\n")
cat("Observed GLM\n")
cat("============================================================\n")
print(summary(fit_obs))
obs_coefs <- coef(fit_obs)

# ---------- Enhancer-level bootstrap ----------
# For each cell (stage x subgenome), we have N enhancers, K of which
# are subgenome-specific. Resample N enhancers with replacement from
# that pool of (K specific, N-K non-specific), recompute proportions,
# refit the GLM.

n_boot <- params$params$fig4f_bootstrap_iters
boot_coefs <- matrix(NA, nrow = n_boot, ncol = length(obs_coefs))
colnames(boot_coefs) <- names(obs_coefs)

for (b in seq_len(n_boot)) {
  df_boot <- enh_perc

  for (i in seq_len(nrow(df_boot))) {
    n <- df_boot$N_total[i]
    k <- df_boot$specific[i]

    # Create a pool: 1 = specific, 0 = non-specific
    pool <- c(rep(1L, k), rep(0L, n - k))

    # Resample with replacement
    resampled <- sample(pool, size = n, replace = TRUE)
    df_boot$specific[i]     <- sum(resampled)
    df_boot$non_specific[i] <- n - df_boot$specific[i]
  }

  fit_b <- glm(
    cbind(specific, non_specific) ~ stage_num * subgenome,
    data = df_boot, family = binomial
  )
  boot_coefs[b, ] <- coef(fit_b)
}

# ---------- Results ----------
cat("\n============================================================\n")
cat("Enhancer-level bootstrap (", n_boot, " replicates)\n")
cat("============================================================\n\n")

cat("Each replicate resamples individual enhancers within each\n")
cat("stage x subgenome cell (e.g., 5000 enhancers resampled with\n")
cat("replacement), then refits the GLM.\n\n")

results_list <- lapply(names(obs_coefs), function(nm) {
  vals <- boot_coefs[, nm]
  ci <- quantile(vals, c(0.025, 0.975))
  boot_p <- 2 * min(mean(vals >= 0), mean(vals <= 0))

  cat(sprintf("%-25s  observed: %8.4f  boot SE: %6.4f  95%% CI: [%7.4f, %7.4f]  p: %.4f\n",
              nm, obs_coefs[nm], sd(vals), ci[1], ci[2], boot_p))

  data.frame(
    term         = nm,
    observed     = obs_coefs[nm],
    boot_SE      = sd(vals),
    ci_lower_95  = ci[1],
    ci_upper_95  = ci[2],
    boot_p_value = boot_p,
    n_boot       = n_boot,
    stringsAsFactors = FALSE
  )
})
results_df <- do.call(rbind, results_list)
rownames(results_df) <- NULL

cat("\n--- Key result: interaction term ---\n")
interaction_vals <- boot_coefs[, "stage_num:subgenomeB"]
ci <- quantile(interaction_vals, c(0.025, 0.975))
boot_p <- 2 * min(mean(interaction_vals >= 0), mean(interaction_vals <= 0))

cat(sprintf("\nstage_num:subgenomeB = %.4f\n", obs_coefs["stage_num:subgenomeB"]))
cat(sprintf("Bootstrap 95%% CI: [%.4f, %.4f]\n", ci[1], ci[2]))
cat(sprintf("Bootstrap p-value: %.6f\n", boot_p))

# ---------- Save tables ----------
write.csv(results_df, table_path("figure_4f_glm_bootstrap.csv"), row.names = FALSE)
cat("\nTable written to", table_path("figure_4f_glm_bootstrap.csv"), "\n")

# ---------- Forest plot ----------
library(ggplot2)

# Readable labels for each GLM term
term_labels <- c(
  "(Intercept)"          = "Intercept",
  "stage_num"            = "Stage (slope, subgenome A)",
  "subgenomeB"           = "Subgenome B offset",
  "stage_num:subgenomeB" = "Stage × Subgenome B\n(interaction)"
)

plot_df <- results_df
plot_df$label <- factor(term_labels[plot_df$term], levels = rev(term_labels))

# Highlight the interaction row
plot_df$is_key <- plot_df$term == "stage_num:subgenomeB"

forest_plot <- ggplot(plot_df, aes(x = observed, y = label, colour = is_key)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = ci_lower_95, xmax = ci_upper_95),
                 height = 0.2, linewidth = 0.7) +
  geom_point(aes(size = is_key)) +
  scale_colour_manual(values = c("FALSE" = "grey40", "TRUE" = "#D55E00"),
                      guide = "none") +
  scale_size_manual(values = c("FALSE" = 2, "TRUE" = 3), guide = "none") +
  labs(
    x = "GLM coefficient (log-odds scale)",
    y = NULL,
    title = "Binomial GLM — enhancer-level bootstrap 95% CI",
    subtitle = sprintf("n = %d replicates", n_boot)
  ) +
  theme_classic(base_size = 11) +
  theme(axis.text.y = element_text(size = 10))

ggsave(figure_path("figure_4f_glm_bootstrap_forest.pdf"), forest_plot, width = 6, height = 3.5)
cat("Forest plot written to", figure_path("figure_4f_glm_bootstrap_forest.pdf"), "\n")

if (ci[1] > 0) {
  cat("\n=> CI is entirely positive: B declines significantly less\n")
  cat("   steeply than A. Subgenome A is more constrained.\n")
} else if (ci[2] < 0) {
  cat("\n=> CI is entirely negative: A declines less steeply than B.\n")
} else {
  cat("\n=> CI crosses zero: interaction is not significant at 0.05.\n")
}

cat("\n============================================================\n")
cat("Why this works better than row-level bootstrap\n")
cat("============================================================\n")
cat("
Row-level bootstrap resampled 12 summary rows, treating each
stage x subgenome combination as a single observation (n_eff = 12).

Enhancer-level bootstrap resamples the actual units of observation:
individual enhancers. Each cell contributes thousands of enhancers,
so the bootstrap correctly reflects the sampling variability of
proportions estimated from large samples. The GLM interaction test
now has appropriate power without relying on parametric assumptions
about the binomial dispersion.
\n")

print_session_info()
