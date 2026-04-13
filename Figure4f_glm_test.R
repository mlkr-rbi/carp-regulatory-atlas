library(boot)

# ---------- Data ----------
# Approximate values from Figure 4f
# Percentages are % of homeologous regions that are subgenome-specific
# We back-calculate approximate counts from percentages and totals

stages <- c("DO", "SH", "ES", "MS", "LS", "PH")
stage_num <- 1:6  # numeric for trend

df <- data.frame(
  Stage = factor(stages, levels = stages),
  stage_num = stage_num,
  Enh_A_total = c(4500, 4500, 3500, 9500, 8000, 5500),
  Enh_B_total = c(5000, 5000, 4500, 10000, 8500, 6000),
  Enh_A_pct   = c(11, 11, 4.5, 4.5, 4, 2.5),
  Enh_B_pct   = c(14, 13, 8, 7.5, 7, 5.5),
  TSS_A_pct   = c(6.5, 7.5, 6.5, 6.5, 5.5, 4.5),
  TSS_B_pct   = c(10, 10.5, 9.5, 10, 8.5, 8)
)

# ---------- GLM: Enhancer % ----------
# Reshape to long format
df_long <- data.frame(
  stage_num  = rep(df$stage_num, 2),
  Stage      = rep(df$Stage, 2),
  subgenome  = factor(rep(c("A", "B"), each = 6)),
  pct        = c(df$Enh_A_pct, df$Enh_B_pct),
  total      = c(df$Enh_A_total, df$Enh_B_total)
)

# Back-calculate approximate counts (specific / total)
df_long$specific <- round(df_long$pct / 100 * df_long$total)
df_long$non_specific <- df_long$total - df_long$specific

cat("============================================================\n")
cat("GLM: Enhancer % ~ stage * subgenome (binomial)\n")
cat("============================================================\n\n")

fit_enh <- glm(
  cbind(specific, non_specific) ~ stage_num * subgenome,
  data = df_long, family = binomial
)
print(summary(fit_enh))

cat("\n--- Interpretation ---\n")
cat("stage_num:          trend over development (both subgenomes)\n")
cat("subgenomeB:         overall A vs B difference\n")
cat("stage_num:subgenomeB: differential rate of decline (key test)\n")
cat("  If negative: B declines slower than A (A more constrained)\n")
cat("  If positive: B declines faster than A\n\n")

# ---------- Bootstrap: Enhancer % interaction ----------
cat("============================================================\n")
cat("Bootstrap test for interaction (stage x subgenome)\n")
cat("============================================================\n\n")

set.seed(42)
n_boot <- 10000

# Bootstrap function: fit GLM, return interaction coefficient
# Stratify by subgenome so both levels are always present
boot_fn <- function(data, indices) {
  d <- data[indices, ]
  fit <- glm(
    cbind(specific, non_specific) ~ stage_num * subgenome,
    data = d, family = binomial
  )
  coef(fit)["stage_num:subgenomeB"]
}

# strata ensures both subgenomes are resampled
boot_result <- boot(df_long, boot_fn, R = n_boot,
                    strata = df_long$subgenome)

# Bootstrap CI
boot_ci <- boot.ci(boot_result, type = c("perc", "bca"))

cat("Observed interaction coefficient:", coef(fit_enh)["stage_num:subgenomeB"], "\n")
boot_se <- sd(boot_result$t, na.rm = TRUE)
cat(sprintf("Bootstrap SE: %.4f\n", boot_se))
cat("\nPercentile 95% CI:\n")
print(boot_ci$percent)
if (!is.null(boot_ci$bca)) {
  cat("\nBCa 95% CI:\n")
  print(boot_ci$bca)
}

# Bootstrap p-value (two-sided: is the interaction != 0?)
valid_t <- boot_result$t[!is.na(boot_result$t)]
boot_p <- mean(abs(valid_t - mean(valid_t)) >= abs(boot_result$t0 - mean(valid_t)))
cat(sprintf("\nBootstrap p-value (two-sided): %.4f\n", boot_p))
cat(sprintf("(based on %d valid bootstrap replicates out of %d)\n",
            length(valid_t), n_boot))

# ---------- Permutation test as alternative ----------
cat("\n============================================================\n")
cat("Permutation test: does subgenome label matter for the trend?\n")
cat("============================================================\n\n")

set.seed(42)
n_perm <- 10000
observed_interaction <- coef(fit_enh)["stage_num:subgenomeB"]

perm_interactions <- numeric(n_perm)
for (i in seq_len(n_perm)) {
  perm_data <- df_long
  # Shuffle subgenome labels within each stage
  for (s in unique(perm_data$stage_num)) {
    idx <- which(perm_data$stage_num == s)
    perm_data$subgenome[idx] <- sample(perm_data$subgenome[idx])
  }
  fit_perm <- glm(
    cbind(specific, non_specific) ~ stage_num * subgenome,
    data = perm_data, family = binomial
  )
  perm_interactions[i] <- coef(fit_perm)["stage_num:subgenomeB"]
}

perm_p <- mean(abs(perm_interactions) >= abs(observed_interaction))
cat(sprintf("Observed interaction: %.4f\n", observed_interaction))
cat(sprintf("Permutation p-value (two-sided): %.4f\n", perm_p))
cat(sprintf("(based on %d permutations)\n", n_perm))

# ---------- Summary ----------
cat("\n============================================================\n")
cat("SUMMARY\n")
cat("============================================================\n")
cat("
The GLM tests whether enhancer subgenome-specificity declines
over development and whether the decline is steeper for subgenome A.

- Main effect of stage: does % decline over time?
- Interaction (stage x subgenome): does A decline faster than B?
  A significant interaction means subgenome A is becoming more
  constrained (losing subgenome-specific enhancers faster).

Bootstrapping provides non-parametric CIs for the interaction,
which is valuable here because:
  1. Only 6 stages (few data points for asymptotic inference)
  2. The counts are approximate (extracted from figures)
  3. It avoids reliance on binomial dispersion assumptions

The permutation test provides a complementary p-value that makes
no distributional assumptions at all.
\n")
