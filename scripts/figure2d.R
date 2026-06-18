# ============================================================
# Subgenome TPM expression — ohnolog filtering, k-means
# clustering, and per-cluster gene export
# ============================================================

# ---- Configuration ------------------------------------------
BASE_DIR   <- "D:/CarpAnalysis/RNA-seq"
OUT_DIR    <- BASE_DIR   # change if outputs should go elsewhere

COUNTS_FILE    <- file.path(BASE_DIR, "TPM.csv")
OHNOLOGS_FILE  <- file.path(BASE_DIR, "ohnologsFullListCorrected.csv")
GENENAMES_FILE <- file.path(BASE_DIR, "gene_ID.gene_name_updatedWag113Jan25.csv")

# Filtering: keep genes where the mean TPM across any stage exceeds this
TPM_MEAN_THRESHOLD <- 1

# Replicates per stage (used to define stage groups for filtering)
REPS_PER_STAGE <- 3

# Number of k-means clusters
N_CLUSTERS <- 16

# Custom cluster display order and biological category labels
# Edit these after inspecting the initial k-means output
CLUSTER_ORDER <- c(5, 7, 15, 4, 2, 10, 8, 1, 11, 3, 13, 16, 9, 12, 14, 6)

CLUSTER_CATEGORIES <- c(
  "4"  = "Maternal — both subgenomes",
  "5"  = "Maternal/early-zygotic — both subgenomes",
  "7"  = "Early zygotic — both subgenomes",
  "11" = "Early zygotic — both subgenomes",
  "14" = "Somitogenesis–prehatch — both subgenomes",
  "6"  = "Prehatch — both subgenomes",
  "10" = "Maternal/early-zygotic — subgenome B",
  "16" = "Maternal/early-zygotic — subgenome A",
  "9"  = "ZGA — subgenome B",
  "15" = "ZGA — subgenome A",
  "8"  = "Somitogenesis–prehatch — subgenome B",
  "12" = "Somitogenesis–prehatch — subgenome A",
  "2"  = "Constitutive B / zygotic A",
  "13" = "Constitutive A / zygotic B",
  "1"  = "Constitutive — subgenome B",
  "3"  = "Constitutive — subgenome A"
)

# ---- Libraries ----------------------------------------------
library(data.table)
library(dplyr)
library(pheatmap)
library(factoextra)

setwd(BASE_DIR)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# SECTION 1: Ohnolog filtering and TPM matrix construction
# ============================================================

counts   <- read.csv(COUNTS_FILE)
ohnologs <- read.csv(OHNOLOGS_FILE)

counts_dt <- as.data.table(counts)

# Subset to 1-to-1 ohnologs in each subgenome
counts_B <- counts_dt[gene_id %in% ohnologs$SubgenomeB]
counts_A <- counts_dt[gene_id %in% ohnologs$SubgenomeA]

# Attach ohnolog partner IDs (retained for traceability)
counts_B_merge <- merge(ohnologs, counts_B, by.x = "SubgenomeB", by.y = "gene_id")
counts_A_merge <- merge(ohnologs, counts_A, by.x = "SubgenomeA", by.y = "gene_id")

# Attach gene names from the GTF-derived lookup table
gene_names    <- read.csv(GENENAMES_FILE)
counts_A_named <- merge(gene_names, counts_A_merge, by.x = "gene_id", by.y = "SubgenomeA")
counts_B_named <- merge(gene_names, counts_B_merge, by.x = "gene_id", by.y = "SubgenomeB")

write.csv(counts_A_named, file.path(OUT_DIR, "TPMGA.csv"),  row.names = FALSE)
write.csv(counts_B_named, file.path(OUT_DIR, "TPMGB.csv"),  row.names = FALSE)

# Merge subgenome A and B TPM values into a single paired matrix
counts_AB <- merge(counts_A_named, counts_B_named, by.x = "SubgenomeB", by.y = "gene_id")
write.csv(counts_AB, file.path(OUT_DIR, "TPMGAB_names_merge.csv"), row.names = FALSE)


# ============================================================
# SECTION 2: Subset to mutually annotated ohnolog pairs
# ============================================================

counts_AB <- read.csv(file.path(OUT_DIR, "TPMGAB_names_merge.csv"))

both_annotated   <- subset(counts_AB, gene_name.x == gene_name.y)
single_annotated <- subset(counts_AB, gene_name.x != gene_name.y)

write.csv(both_annotated,   file.path(OUT_DIR, "bothGenomesIDTPM.csv"),  row.names = FALSE)
write.csv(single_annotated, file.path(OUT_DIR, "SingleGenomesIdTPM.csv"),               row.names = FALSE)


# ============================================================
# SECTION 3: Low-expression filtering
# Retain genes whose mean TPM exceeds TPM_MEAN_THRESHOLD in
# at least one developmental stage.
# ============================================================

tpm <- read.csv(file.path(OUT_DIR, "bothGenomesIDTPM.csv"), row.names = 1)

# Identify numeric (TPM) columns
numeric_cols <- which(unlist(lapply(tpm, is.numeric)))
tpm_numeric  <- tpm[, numeric_cols]

# Compute per-stage group means (columns ordered as replicate blocks)
n_stages    <- ncol(tpm_numeric) / REPS_PER_STAGE
group_index <- rep(seq_len(n_stages), each = REPS_PER_STAGE)

stage_means <- sapply(seq_len(n_stages), function(g) {
  rowMeans(tpm_numeric[, group_index == g])
})

keep <- apply(stage_means, 1, function(x) any(x > TPM_MEAN_THRESHOLD))
tpm_filt <- tpm[keep, ]

write.csv(tpm_filt, file.path(OUT_DIR, "bothGenomesIDTPMFiltered.csv"))

# Log2-transform TPM values for clustering (pseudo-count of 1 avoids log(0))
tpm_numeric_filt <- tpm_filt[, numeric_cols[numeric_cols <= ncol(tpm_filt)]]
tpm_log <- log2(tpm_numeric_filt + 1)


# ============================================================
# SECTION 4: Determine optimal cluster number (silhouette)
# ============================================================

mat_scaled <- t(scale(t(as.matrix(tpm_log))))

silhouette_plot <- fviz_nbclust(mat_scaled, kmeans, method = "silhouette")
ggsave(file.path(OUT_DIR, "Silhouette_optimal_clusters.pdf"), silhouette_plot,
       width = 6, height = 4)


# ============================================================
# SECTION 5: K-means clustering heatmap
# ============================================================

HEATMAP_COLOURS <- colorRampPalette(c("navy", "white", "orange"))(50)

set.seed(153)
km <- pheatmap(
  tpm_log,
  scale        = "row",
  kmeans_k     = N_CLUSTERS,
  cluster_cols = FALSE,
  color        = HEATMAP_COLOURS,
  show_rownames = FALSE,
  filename     = file.path(OUT_DIR, "TPM_kmeans_initial.png")
)

# Build cluster annotation data frame
cluster_df <- data.frame(
  Cluster    = factor(km$kmeans$cluster, levels = CLUSTER_ORDER),
  Categories = CLUSTER_CATEGORIES[as.character(km$kmeans$cluster)],
  row.names  = names(km$kmeans$cluster)
)

# Order genes by the custom cluster sequence
ordered_mat <- tpm_log[order(cluster_df$Cluster), ]

pheatmap(
  ordered_mat,
  scale            = "row",
  annotation_row   = cluster_df[, "Categories", drop = FALSE],
  show_rownames    = FALSE,
  show_colnames    = FALSE,
  cluster_rows     = FALSE,
  cluster_cols     = FALSE,
  color            = HEATMAP_COLOURS,
  filename         = file.path(OUT_DIR, "TPM_kmeans_ordered.png")
)


# ============================================================
# SECTION 6: Export gene lists per cluster
# ============================================================

cluster_df$GeneID <- rownames(cluster_df)
genes_by_cluster  <- split(cluster_df$GeneID, cluster_df$Cluster)

lapply(names(genes_by_cluster), function(cl) {
  write.table(
    genes_by_cluster[[cl]],
    file      = file.path(OUT_DIR, paste0("Genes_cluster_", cl, ".txt")),
    row.names = FALSE,
    col.names = FALSE,
    quote     = FALSE
  )
})

message(sprintf("Cluster gene lists written to: %s", OUT_DIR))