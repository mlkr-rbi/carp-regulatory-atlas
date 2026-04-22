counts <- matrix(c(40777, 28968, 17922, 34335,
                   43234, 32888, 21866, 34286),
                 nrow = 4, ncol = 2)
rownames(counts) <- c("Non-orthologous", "Orthologous_regions",
                      "Orthologous_PADREs", "Ortho_and_homologous")
colnames(counts) <- c("A", "B")

cat("============================================================\n")
cat("Contingency table (counts)\n")
cat("============================================================\n")
print(counts)
cat("\nColumn totals:", colSums(counts), "\n")

cat("\n============================================================\n")
cat("Proportions within each subgenome\n")
cat("============================================================\n")
print(round(prop.table(counts, margin = 2) * 100, 2))

cat("\n============================================================\n")
cat("Omnibus Chi-squared test\n")
cat("============================================================\n")
res <- chisq.test(counts)
print(res)

n <- sum(counts)
k <- min(nrow(counts), ncol(counts))
V <- sqrt(res$statistic / (n * (k - 1)))
cat("Cramer V:", round(V, 4), "\n")

cat("\n============================================================\n")
cat("Standardized residuals (which cells drive the difference?)\n")
cat("============================================================\n")
print(round(res$stdres, 2))

cat("\n============================================================\n")
cat("Post-hoc: per-category proportion tests (A vs B)\n")
cat("============================================================\n")
pvals <- numeric(4)
for (i in 1:4) {
  cat("\n---", rownames(counts)[i], "---\n")
  tot <- colSums(counts)
  pt <- prop.test(counts[i, ], tot)
  cat("  A:", round(counts[i,1]/tot[1]*100, 2), "%  B:", round(counts[i,2]/tot[2]*100, 2), "%\n")
  cat("  diff:", round((counts[i,1]/tot[1] - counts[i,2]/tot[2])*100, 2), "pp\n")
  cat("  chi-sq:", round(pt$statistic, 2), " p =", format.pval(pt$p.value, digits = 3), "\n")
  pvals[i] <- pt$p.value
}

cat("\n============================================================\n")
cat("BH-adjusted p-values\n")
cat("============================================================\n")
adj <- p.adjust(pvals, method = "BH")
for (i in 1:4) {
  cat(sprintf("  %-25s  raw p = %-12s  adj p = %-12s\n",
              rownames(counts)[i],
              format.pval(pvals[i], digits = 3),
              format.pval(adj[i], digits = 3)))
}
