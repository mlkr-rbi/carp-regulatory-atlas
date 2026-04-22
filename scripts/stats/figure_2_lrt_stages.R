#######################################################################################
#        Figure 2 - edgeR LRT for DE across developmental stages                       #
#######################################################################################
# Manuscript Results §Fig 2 reports an edgeR likelihood-ratio test across the
# six stages on the gene-level counts matrix, with 36,054 of 38,114 annotated
# carp genes retained at > 10 counts. This script reproduces that test.
#
# Inputs:
#   - params$inputs$gene_counts_featurecounts
#     Gene-level featureCounts output: 6 columns of metadata
#     (Geneid/Chr/Start/End/Strand/Length) followed by one count column per
#     BAM. Column names are parsed for the stage token — see stage_from_colname
#     below; tweak if your BAM names use a different convention.
#
# Outputs:
#   - results/tables/stats_figure_2_lrt_stages.tsv
#     n_genes, n_kept (> 10 counts), LRT statistic, df, p-value,
#     n_significant at FDR ≤ 0.05.
#   - results/tables/stats_figure_2_lrt_topgenes.tsv (top 200 by FDR)
#######################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(edgeR)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()
set.seed(params$params$random_seed)

FDR <- params$params$fdr_threshold
STAGES <- params$params$dev_stages

# --- Input ------------------------------------------------------------------
gene_counts_path <- resolve_input(params$inputs$gene_counts_featurecounts)
raw <- read_tsv(gene_counts_path, comment = "#", show_col_types = FALSE)

counts_m <- as.matrix(raw[, 7:ncol(raw)])
rownames(counts_m) <- raw$Geneid

# --- Infer stage from BAM column name ---------------------------------------
# Stage tokens that appear in per-replicate BAM filenames on the hub.
stage_tokens <- c(
  Dome     = "Dome|Late_blastula|LateBlastula|LB",
  Shield   = "Shield|Gastrula|GA",
  Esomites = "EarlySom|Early_segmentation|Esomites|ES",
  Msomites = "MidSom|Mid_segmentation|Msomites|MS",
  Lsomites = "LateSom|Late_segmentation|Lsomites|LS",
  PreHatch = "Prehatch|Prehatching|PreHatch|PH")

stage_from_colname <- function(cn) {
  for (s in names(stage_tokens)) {
    if (grepl(stage_tokens[s], cn, ignore.case = TRUE)) return(s)
  }
  NA_character_
}

stage <- vapply(colnames(counts_m), stage_from_colname, character(1))
if (any(is.na(stage))) {
  stop("Could not infer stage for columns: ",
       paste(colnames(counts_m)[is.na(stage)], collapse = ", "),
       "\nUpdate stage_tokens in this script.")
}
stage <- factor(stage, levels = STAGES)

cat("Sample assignment:\n")
print(data.frame(sample = colnames(counts_m), stage = stage))

# --- edgeR LRT --------------------------------------------------------------
y <- DGEList(counts = counts_m, group = stage)
keep <- rowSums(y$counts) > 10
n_total <- nrow(y)
n_kept <- sum(keep)
y <- y[keep, , keep.lib.sizes = FALSE]

y <- normLibSizes(y)
design <- model.matrix(~ stage)
y <- estimateDisp(y, design)

fit <- glmFit(y, design)
lrt <- glmLRT(fit, coef = 2:ncol(design))

tt <- topTags(lrt, n = Inf)$table
n_sig <- sum(tt$FDR <= FDR, na.rm = TRUE)

cat(sprintf("\nTotal genes: %d  |  kept (>10 counts): %d  |  FDR<=%.2f: %d\n",
            n_total, n_kept, FDR, n_sig))

# --- Write outputs ----------------------------------------------------------
summary_tbl <- tibble(
  n_genes_total    = n_total,
  n_genes_kept     = n_kept,
  n_stages         = nlevels(stage),
  lrt_df           = ncol(design) - 1,
  n_significant    = n_sig,
  fdr_threshold    = FDR)
write_tsv(summary_tbl, table_path("stats_figure_2_lrt_stages.tsv"))

tt$Geneid <- rownames(tt)
write_tsv(head(tt, 200), table_path("stats_figure_2_lrt_topgenes.tsv"))

print_session_info()
