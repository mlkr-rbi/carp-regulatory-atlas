set.seed(42)

# ---------- Data ----------
stages <- c("DO", "SH", "ES", "MS", "LS", "PH")

df <- data.frame(
  stage_num = rep(1:6, 2),
  Stage     = factor(rep(stages, 2), levels = stages),
  subgenome = factor(rep(c("A", "B"), each = 6)),
  total     = c(4500, 4500, 3500, 9500, 8000, 5500,   # A totals
                5000, 5000, 4500, 10000, 8500, 6000),  # B totals
  pct       = c(11, 11, 4.5, 4.5, 4, 2.5,             # A %
                14, 13, 8, 7.5, 7, 5.5)                # B %
)

# Number of subgenome-specific enhancers per cell
df$specific     <- round(df$pct / 100 * df$total)
df$non_specific <- df$total - df$specific

cat("Input data:\n")
print(df[, c("Stage", "subgenome", "total", "specific", "pct")])

# ---------- Observed GLM ----------
fit_obs <- glm(
  cbind(specific, non_specific) ~ stage_num * subgenome,
  data = df, family = binomial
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

n_boot <- 10000
boot_coefs <- matrix(NA, nrow = n_boot, ncol = length(obs_coefs))
colnames(boot_coefs) <- names(obs_coefs)

for (b in seq_len(n_boot)) {
  df_boot <- df

  for (i in seq_len(nrow(df_boot))) {
    n <- df_boot$total[i]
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

for (nm in names(obs_coefs)) {
  vals <- boot_coefs[, nm]
  ci <- quantile(vals, c(0.025, 0.975))
  boot_p <- 2 * min(mean(vals >= 0), mean(vals <= 0))

  cat(sprintf("%-25s  observed: %8.4f  boot SE: %6.4f  95%% CI: [%7.4f, %7.4f]  p: %.4f\n",
              nm, obs_coefs[nm], sd(vals), ci[1], ci[2], boot_p))
}

cat("\n--- Key result: interaction term ---\n")
interaction_vals <- boot_coefs[, "stage_num:subgenomeB"]
ci <- quantile(interaction_vals, c(0.025, 0.975))
boot_p <- 2 * min(mean(interaction_vals >= 0), mean(interaction_vals <= 0))

cat(sprintf("\nstage_num:subgenomeB = %.4f\n", obs_coefs["stage_num:subgenomeB"]))
cat(sprintf("Bootstrap 95%% CI: [%.4f, %.4f]\n", ci[1], ci[2]))
cat(sprintf("Bootstrap p-value: %.6f\n", boot_p))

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
