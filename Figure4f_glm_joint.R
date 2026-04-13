set.seed(42)

# ---------- Data ----------
stages <- c("DO", "SH", "ES", "MS", "LS", "PH")

# Enhancer data
enh <- data.frame(
  stage_num    = rep(1:6, 2),
  Stage        = factor(rep(stages, 2), levels = stages),
  subgenome    = factor(rep(c("A", "B"), each = 6)),
  feature_type = factor("Enhancer"),
  total        = c(4500, 4500, 3500, 9500, 8000, 5500,
                   5000, 5000, 4500, 10000, 8500, 6000),
  pct          = c(11, 11, 4.5, 4.5, 4, 2.5,
                   14, 13, 8, 7.5, 7, 5.5)
)

# Promoter/TSS data
tss <- data.frame(
  stage_num    = rep(1:6, 2),
  Stage        = factor(rep(stages, 2), levels = stages),
  subgenome    = factor(rep(c("A", "B"), each = 6)),
  feature_type = factor("TSS"),
  total        = c(10500, 10500, 10000, 10500, 10000, 10000,
                   12000, 12000, 11500, 12500, 12000, 11500),
  pct          = c(6.5, 7.5, 6.5, 6.5, 5.5, 4.5,
                   10, 10.5, 9.5, 10, 8.5, 8)
)

df <- rbind(enh, tss)
df$specific     <- round(df$pct / 100 * df$total)
df$non_specific <- df$total - df$specific

cat("Input data:\n")
print(df[, c("Stage", "subgenome", "feature_type", "total", "specific", "pct")])

# ==========================================================
# 1. Separate GLMs for comparison
# ==========================================================
cat("\n============================================================\n")
cat("Separate GLMs\n")
cat("============================================================\n")

fit_enh <- glm(cbind(specific, non_specific) ~ stage_num * subgenome,
               data = df[df$feature_type == "Enhancer", ], family = binomial)
fit_tss <- glm(cbind(specific, non_specific) ~ stage_num * subgenome,
               data = df[df$feature_type == "TSS", ], family = binomial)

cat("\n--- Enhancer ---\n")
print(coef(summary(fit_enh)))
cat("\n--- TSS ---\n")
print(coef(summary(fit_tss)))

# ==========================================================
# 2. Joint GLM with three-way interaction
# ==========================================================
cat("\n============================================================\n")
cat("Joint GLM: stage * subgenome * feature_type\n")
cat("============================================================\n\n")

fit_joint <- glm(
  cbind(specific, non_specific) ~ stage_num * subgenome * feature_type,
  data = df, family = binomial
)
print(summary(fit_joint))

cat("\n--- Key terms ---\n")
cat("stage_num:subgenome               = A vs B differential decline (pooled)\n")
cat("stage_num:feature_type            = enhancer vs TSS decline rate difference\n")
cat("subgenome:feature_type            = A-B gap differs between enh and TSS?\n")
cat("stage_num:subgenome:feature_type  = THE KEY: does the A-vs-B differential\n")
cat("                                    decline differ between enhancers and TSS?\n")

# ==========================================================
# 3. Element-level bootstrap of the joint model
# ==========================================================
cat("\n============================================================\n")
cat("Element-level bootstrap (joint model)\n")
cat("============================================================\n\n")

n_boot <- 10000
obs_coefs <- coef(fit_joint)
boot_coefs <- matrix(NA, nrow = n_boot, ncol = length(obs_coefs))
colnames(boot_coefs) <- names(obs_coefs)

for (b in seq_len(n_boot)) {
  df_boot <- df

  for (i in seq_len(nrow(df_boot))) {
    n <- df_boot$total[i]
    k <- df_boot$specific[i]

    # Resample individual elements (enhancers or promoters)
    resampled_k <- rbinom(1, size = n, prob = k / n)
    df_boot$specific[i]     <- resampled_k
    df_boot$non_specific[i] <- n - resampled_k
  }

  fit_b <- glm(
    cbind(specific, non_specific) ~ stage_num * subgenome * feature_type,
    data = df_boot, family = binomial
  )
  boot_coefs[b, ] <- coef(fit_b)
}

# ---------- Report all terms ----------
cat(sprintf("%-45s  %9s  %8s  %19s  %s\n",
            "Term", "Observed", "Boot SE", "95% CI", "p"))
cat(paste(rep("-", 100), collapse = ""), "\n")

for (nm in names(obs_coefs)) {
  vals <- boot_coefs[, nm]
  ci <- quantile(vals, c(0.025, 0.975))
  boot_p <- 2 * min(mean(vals >= 0), mean(vals <= 0))

  cat(sprintf("%-45s  %9.4f  %8.4f  [%7.4f, %7.4f]  %.6f\n",
              nm, obs_coefs[nm], sd(vals), ci[1], ci[2], boot_p))
}

# ---------- Focus on the three-way interaction ----------
key_term <- "stage_num:subgenomeBB:feature_typeTSS"
# Name might vary depending on factor coding; find it
key_idx <- grep("stage_num.*subgenome.*feature_type", names(obs_coefs))
if (length(key_idx) == 1) {
  key_term <- names(obs_coefs)[key_idx]
}

cat("\n============================================================\n")
cat("THREE-WAY INTERACTION: ", key_term, "\n")
cat("============================================================\n\n")

key_vals <- boot_coefs[, key_term]
key_ci   <- quantile(key_vals, c(0.025, 0.975))
key_p    <- 2 * min(mean(key_vals >= 0), mean(key_vals <= 0))

cat(sprintf("Observed:       %8.4f\n", obs_coefs[key_term]))
cat(sprintf("Bootstrap SE:   %8.4f\n", sd(key_vals)))
cat(sprintf("Bootstrap 95%% CI: [%.4f, %.4f]\n", key_ci[1], key_ci[2]))
cat(sprintf("Bootstrap p:    %.6f\n", key_p))

cat("\nInterpretation:\n")
cat("This tests whether the subgenome A-vs-B differential decline\n")
cat("is DIFFERENT for enhancers compared to promoters.\n\n")

if (key_ci[2] < 0) {
  cat("=> Negative and significant: the A-B differential decline is\n")
  cat("   STRONGER for enhancers than for promoters. The constraint\n")
  cat("   on subgenome A is enhancer-specific, not a genome-wide bias.\n")
  cat("   Promoters provide a stable baseline where B dominance is\n")
  cat("   maintained but does not widen — the hourglass effect is\n")
  cat("   regulatory-layer-specific.\n")
} else if (key_ci[1] > 0) {
  cat("=> Positive and significant: the A-B differential decline is\n")
  cat("   WEAKER for enhancers than promoters (unexpected).\n")
} else {
  cat("=> CI crosses zero: no significant difference in how the\n")
  cat("   A-B gap changes between enhancers and promoters.\n")
}

# ---------- Summary comparison ----------
cat("\n============================================================\n")
cat("SUMMARY: Enhancer vs Promoter behavior\n")
cat("============================================================\n\n")

enh_interaction <- boot_coefs[, "stage_num:subgenomeB"]
tss_interaction <- enh_interaction + boot_coefs[, key_term]

cat("Two-way interaction (stage x subgenome) by feature type:\n\n")
cat(sprintf("  Enhancers: %.4f  [%.4f, %.4f]\n",
            obs_coefs["stage_num:subgenomeB"],
            quantile(enh_interaction, 0.025),
            quantile(enh_interaction, 0.975)))
cat(sprintf("  TSS:       %.4f  [%.4f, %.4f]\n",
            obs_coefs["stage_num:subgenomeB"] + obs_coefs[key_term],
            quantile(tss_interaction, 0.025),
            quantile(tss_interaction, 0.975)))

cat("\n  Positive = B declines slower than A (A more constrained)\n")
cat("  Closer to zero = A and B decline at similar rates\n")
cat("\n  If enhancer interaction >> TSS interaction, the constraint\n")
cat("  on subgenome A is enhancer-specific.\n")
