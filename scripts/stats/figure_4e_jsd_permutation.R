#######################################################################################
#   Figure 4e - permutation test of subgenome A vs B peak-projection divergence (JSD) #
#######################################################################################
# Figure 4e plots, per stage and element type (active enhancers = EnhA; active
# promoters = TssA1/TssA2), the Jensen-Shannon divergence (JSD) between the
# accessibility of a subgenome's PADREs and the accessibility of their
# homeologous regions (projections) in the other subgenome.
#
# Test, per stage x element type:
#   statistic  delta = JSD(B) - JSD(A)
#   H0         peak-projection divergence is the same for A and B elements
#   H1         it differs (two-sided)
#   null       PADRE-projection pairs from A and B are pooled and the A/B labels
#              permuted (group sizes kept, so the null carries the same
#              sample-size dependence of JSD as the observed statistic).
#   p          (1 + #{|delta_perm| >= |delta_obs|}) / (n_perm + 1)
#   multiple   Holm correction across all stage x element-type tests.
# 95% CIs for each JSD come from resampling PADRE-projection pairs within group.
#
# Pairing: each PADRE is matched to its own projection by Geneid. figure_4.R
# pairs them by row position after filtering. The two count tables are in
# different orders overall, but within each subgenome they share the same
# order, so figure_4.R's pairing is correct (it relies on that file ordering).
# The row-position JSD is recomputed here as a check; it must equal the
# matched one.
#
# JSD is computed as philentropy::JSD(est.prob = "empirical") with log2 units;
# the implementation below is checked against philentropy on the observed data.
#
# Inputs (params.yaml):
#   - inputs$padres_counts          PADRE featureCounts (replicate columns)
#   - inputs$projection_counts      projection featureCounts (merged BAMs)
#   - inputs$padres_classes_rdata   per-stage ChromHMM state + subgenome per PADRE
#   - params$fig4e_permutations     (default 10000)
#   - params$fig4e_bootstrap_iters  (default 2000)
#
# Second test (enhancers vs promoters), per stage x subgenome:
#   statistic  delta = JSD(enhancers) - JSD(promoters), same permutation
#              scheme with element-type labels; Holm across its 12 tests.
#
# Outputs:
#   - results/tables/stats_figure_4e_jsd_permutation.tsv / .csv   (A vs B)
#   - results/tables/stats_figure_4e_jsd_enh_vs_tss.tsv / .csv    (enh vs tss)
#   - results/tables/stats_figure_4e_jsd_pairing_check.tsv
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(GenomicRanges)
  library(philentropy)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()
set.seed(params$params$random_seed)

n_perm <- params$params$fig4e_permutations
if (is.null(n_perm)) n_perm <- 10000
n_boot <- params$params$fig4e_bootstrap_iters
if (is.null(n_boot)) n_boot <- 2000

# Stage keys as used in padres_classes.RData, with the matching count-column
# stage names and the figure abbreviations, in developmental order.
stage_map <- tibble(
  key   = c("Dome", "Shield", "Esomites", "Msomites", "Lsomites", "PreHatch"),
  count = c("Late_blastula", "Gastrula", "Early_segmentation",
            "Mid_segmentation", "Late_segmentation", "Prehatching"),
  abbr  = c("LB", "GA", "ES", "MS", "LS", "PH"))

element_states <- list(enh = "EnhA", tss = c("TssA1", "TssA2"))

# --- Inputs -----------------------------------------------------------------
padre_counts <- read_tsv(resolve_input(params$inputs$padres_counts),
                         comment = "#", show_col_types = FALSE)
proj_counts  <- read_tsv(resolve_input(params$inputs$projection_counts),
                         comment = "#", show_col_types = FALSE)
env <- new.env()
load(resolve_input(params$inputs$padres_classes_rdata), envir = env)
padres_classes <- env$padres

# Length-normalised signal per stage (replicates summed for PADREs; merged BAM
# for projections). figure_4.R additionally rescales to TPM and divides by the
# mean; both are constant factors that the empirical JSD normalises away.
padre_signal <- sapply(stage_map$count, function(s) {
  cols <- grep(paste0("^", s, "_R[1-3]"), colnames(padre_counts), value = TRUE)
  stopifnot(length(cols) == 3)
  rowSums(padre_counts[, cols]) / padre_counts$Length
})
rownames(padre_signal) <- padre_counts$Geneid

proj_signal <- sapply(stage_map$count, function(s) {
  col <- grep(paste0("/", s, "_merged\\.bam$"), colnames(proj_counts), value = TRUE)
  stopifnot(length(col) == 1)
  proj_counts[[col]] / proj_counts$Length
})
rownames(proj_signal) <- proj_counts$Geneid

# --- JSD (vectorised; equivalent to philentropy::JSD empirical, log2) -------
jsd <- function(p, q) {
  p <- p / sum(p); q <- q / sum(q); m <- (p + q) / 2
  kl <- function(a) { i <- a > 0; sum(a[i] * log2(a[i] / m[i])) }
  0.5 * kl(p) + 0.5 * kl(q)
}

# --- Per stage x element type ----------------------------------------------
cells <- list()
pairing <- list()
pairs <- list()
for (i in seq_len(nrow(stage_map))) {
  st <- stage_map[i, ]
  cls <- as.data.frame(mcols(padres_classes[[paste0(st$key, "_10")]]))
  for (el in names(element_states)) {
    sel <- cls %>%
      filter(name %in% element_states[[el]], Geneid %in% proj_counts$Geneid)
    ids <- split(sel$Geneid, sel$subgenome)
    stopifnot(all(c("A", "B") %in% names(ids)))

    # Matched by Geneid (correct pairing)
    pk <- lapply(ids, function(g) padre_signal[g, st$count])
    pj <- lapply(ids, function(g) proj_signal[g, st$count])
    obs <- c(A = jsd(pk$A, pj$A), B = jsd(pk$B, pj$B))

    # Check against philentropy on the observed data
    ref <- suppressMessages(c(
      A = JSD(rbind(pk$A, pj$A), est.prob = "empirical"),
      B = JSD(rbind(pk$B, pj$B), est.prob = "empirical")))
    stopifnot(isTRUE(all.equal(unname(obs), unname(ref), tolerance = 1e-8)))

    # Row-position pairing as in figure_4.R (comparison only)
    rowpos <- sapply(c("A", "B"), function(sg) {
      g <- ids[[sg]]
      jsd(padre_signal[rownames(padre_signal) %in% g, st$count],
          proj_signal[rownames(proj_signal) %in% g, st$count])
    })

    # Permutation test on delta = JSD(B) - JSD(A)
    all_pk <- c(pk$A, pk$B); all_pj <- c(pj$A, pj$B)
    nA <- length(pk$A); n <- length(all_pk)
    delta_obs <- obs[["B"]] - obs[["A"]]
    delta_perm <- replicate(n_perm, {
      a <- sample.int(n, nA)
      jsd(all_pk[-a], all_pj[-a]) - jsd(all_pk[a], all_pj[a])
    })
    p_perm <- (1 + sum(abs(delta_perm) >= abs(delta_obs))) / (n_perm + 1)

    # Bootstrap CIs per group (resample PADRE-projection pairs)
    boot_ci <- lapply(c("A", "B"), function(sg) {
      x <- pk[[sg]]; y <- pj[[sg]]; m <- length(x)
      b <- replicate(n_boot, { k <- sample.int(m, m, replace = TRUE); jsd(x[k], y[k]) })
      unname(quantile(b, c(0.025, 0.975)))
    })
    names(boot_ci) <- c("A", "B")

    # Keep the pairs for the enhancer vs promoter tests below
    pairs[[paste(st$abbr, el, sep = "_")]] <- list(pk = pk, pj = pj)

    cells[[length(cells) + 1]] <- tibble(
      stage = st$abbr, element = el,
      n_A = nA, n_B = length(pk$B),
      jsd_A = obs[["A"]], jsd_A_ci_low = boot_ci$A[1], jsd_A_ci_high = boot_ci$A[2],
      jsd_B = obs[["B"]], jsd_B_ci_low = boot_ci$B[1], jsd_B_ci_high = boot_ci$B[2],
      delta_B_minus_A = delta_obs,
      direction = if (delta_obs > 0) "B > A" else "A > B",
      p_perm = p_perm, n_perm = n_perm)

    pairing[[length(pairing) + 1]] <- tibble(
      stage = st$abbr, element = el,
      jsd_A_matched = obs[["A"]], jsd_A_rowpos_figure4 = rowpos[["A"]],
      jsd_B_matched = obs[["B"]], jsd_B_rowpos_figure4 = rowpos[["B"]])

    message(sprintf("%s %s: nA=%d nB=%d JSD A=%.4f B=%.4f delta=%+.4f p=%.4g",
                    st$abbr, el, nA, length(pk$B), obs[["A"]], obs[["B"]],
                    delta_obs, p_perm))
  }
}

out <- bind_rows(cells) %>%
  mutate(p_adj_holm = p.adjust(p_perm, method = "holm"))
pairing_tbl <- bind_rows(pairing)

cat("\nPermutation tests, JSD(B) - JSD(A), Holm-adjusted across",
    nrow(out), "tests:\n")
print(out %>% select(stage, element, n_A, n_B, jsd_A, jsd_B,
                     delta_B_minus_A, p_perm, p_adj_holm), n = Inf, width = 200)
cat("\nPairing check (matched by Geneid vs row position as in figure_4.R):\n")
print(pairing_tbl, n = Inf, width = 200)

write_tsv(out, table_path("stats_figure_4e_jsd_permutation.tsv"))
write_csv(out, table_path("stats_figure_4e_jsd_permutation.csv"))
write_tsv(pairing_tbl, table_path("stats_figure_4e_jsd_pairing_check.tsv"))

# --- Enhancers vs promoters, per stage x subgenome ----------------------------
# Same permutation scheme as above, with element type as the label:
#   statistic  delta = JSD(enhancers) - JSD(promoters)
#   null       enhancer and promoter PADRE-projection pairs of one subgenome
#              and stage pooled, element labels permuted (group sizes kept).
#   multiple   Holm correction across the 12 stage x subgenome tests
#              (separate family from the A vs B tests).
# Runs after the A vs B loop so the A vs B results do not depend on this block.
ev <- list()
for (i in seq_len(nrow(stage_map))) {
  st <- stage_map[i, ]
  for (sg in c("A", "B")) {
    e <- pairs[[paste(st$abbr, "enh", sep = "_")]]
    t <- pairs[[paste(st$abbr, "tss", sep = "_")]]
    all_pk <- c(e$pk[[sg]], t$pk[[sg]]); all_pj <- c(e$pj[[sg]], t$pj[[sg]])
    nE <- length(e$pk[[sg]]); n <- length(all_pk)
    jsd_enh <- jsd(e$pk[[sg]], e$pj[[sg]])
    jsd_tss <- jsd(t$pk[[sg]], t$pj[[sg]])
    delta_obs <- jsd_enh - jsd_tss
    delta_perm <- replicate(n_perm, {
      k <- sample.int(n, nE)
      jsd(all_pk[k], all_pj[k]) - jsd(all_pk[-k], all_pj[-k])
    })
    p_perm <- (1 + sum(abs(delta_perm) >= abs(delta_obs))) / (n_perm + 1)
    ev[[length(ev) + 1]] <- tibble(
      stage = st$abbr, subgenome = sg,
      n_enh = nE, n_tss = n - nE,
      jsd_enh = jsd_enh, jsd_tss = jsd_tss,
      delta_enh_minus_tss = delta_obs,
      direction = if (delta_obs > 0) "enh > tss" else "tss > enh",
      p_perm = p_perm, n_perm = n_perm)
    message(sprintf("%s %s: enh=%.4f tss=%.4f delta=%+.4f p=%.4g",
                    st$abbr, sg, jsd_enh, jsd_tss, delta_obs, p_perm))
  }
}
out_ev <- bind_rows(ev) %>%
  mutate(p_adj_holm = p.adjust(p_perm, method = "holm"))

cat("\nPermutation tests, JSD(enhancers) - JSD(promoters), Holm-adjusted across",
    nrow(out_ev), "tests:\n")
print(out_ev, n = Inf, width = 200)

write_tsv(out_ev, table_path("stats_figure_4e_jsd_enh_vs_tss.tsv"))
write_csv(out_ev, table_path("stats_figure_4e_jsd_enh_vs_tss.csv"))

print_session_info()
