# ============================================================
# Subgenome-biased expression analysis in common carp (Cyprinus carpio)
# DESeq2 pipeline: ohnolog filtering → differential expression →
# VST normalisation → PCA → k-means clustering → alluvial plot
# ============================================================

# ---- Configuration ------------------------------------------
# Edit these paths and parameters; no other changes should be needed.

BASE_DIR    <- "D:/CarpAnalysis/RNA-seq"
OUT_DIR     <- file.path(BASE_DIR, "DEGsAllStages")

COUNTS_FILE       <- file.path(BASE_DIR, "MatrixOfRawCounts.txt")
OHNOLOGS_FILE     <- file.path(BASE_DIR, "ohnologsFullList.csv")
GENENAMES_FILE    <- file.path(BASE_DIR, "gene_ID.gene_name_updatedWag113Jan25.csv")
SAMPLETABLE_FILE  <- file.path(BASE_DIR, "SampleTable.txt")
TPM_FILE          <- file.path(BASE_DIR, "TPM_filt.csv")   # used in heatmap section

# DESeq2 filtering thresholds
MIN_COUNT         <- 10     # minimum count per gene
MIN_SAMPLES       <- 3      # minimum number of samples exceeding MIN_COUNT
LFC_THRESHOLD     <- 1      # |log2FC| threshold for subgenome bias
PADJ_THRESHOLD    <- 0.001  # adjusted p-value threshold

# Number of k-means clusters for gene expression clustering
N_CLUSTERS <- 10

# Colour palette shared across the whole script (one entry per stage,
# ordered earliest → latest)
STAGE_COLS <- c(
  "Unfertilised eggs"   = "#B2182B",
  "64-cells"            = "#EF8A62",
  "128-cells"           = "#FFD92F",
  "512-cells"           = "#D6E016",
  "1K-cells"            = "#C5D594",
  "Sphere"              = "#66C24A",
  "Dome"                = "#238443",
  "Shield"              = "#00BFC4",
  "Early segmentation" = "#A6CEE3",
  "Mid segmentation"   = "#1F78B4",
  "Early pharyngula"  = "#08306B",
  "Late pharyngula"    = "#6B3D2E"
)

# ---- Libraries ----------------------------------------------
library(tidyverse)
library(data.table)
library(DESeq2)
library(pheatmap)
library(NbClust)
library(rgl)
library(ggalluvial)

setwd(BASE_DIR)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# SECTION 1: Ohnolog filtering and count matrix construction
# ============================================================

counts   <- read.delim(COUNTS_FILE, quote = "")
ohnologs <- read.csv(OHNOLOGS_FILE)

counts_dt <- as.data.table(counts)

# Subset raw counts to 1-to-1 ohnologs in each subgenome
counts_B <- counts_dt[gene_id %in% ohnologs$SubgenomeB]
counts_A <- counts_dt[gene_id %in% ohnologs$SubgenomeA]

# Attach ohnolog partner IDs (retained for traceability of unannotated genes)
counts_B_merge <- merge(ohnologs, counts_B, by.x = "SubgenomeB", by.y = "gene_id")
counts_A_merge <- merge(ohnologs, counts_A, by.x = "SubgenomeA", by.y = "gene_id")

# Attach gene names from the GTF-derived lookup table
gene_names <- read.csv(GENENAMES_FILE)
counts_A_named <- merge(gene_names, counts_A_merge, by.x = "gene_id", by.y = "SubgenomeA")
counts_B_named <- merge(gene_names, counts_B_merge, by.x = "gene_id", by.y = "SubgenomeB")

write.csv(counts_A_named, file.path(BASE_DIR, "CountsGA_namesUniquelyMapped.csv"), row.names = FALSE)
write.csv(counts_B_named, file.path(BASE_DIR, "CountsGB_namesUniquelyMapped.csv"), row.names = FALSE)

# Merge subgenome A and B counts into a single paired matrix
counts_AB <- merge(counts_A_named, counts_B_named,
                   by.x = "SubgenomeB", by.y = "gene_id")
write.csv(counts_AB, file.path(BASE_DIR, "CountsGAB_names_mergeRawCountsUniquelyMapped.csv"),
          row.names = FALSE)


# ============================================================
# SECTION 2: Harmonise gene names between subgenomes
# Propagates the annotated name to the unannotated ohnolog
# where only one copy carries a gene symbol, and normalises
# capitalisation where names refer to the same gene.
# ============================================================

counts_AB <- read.csv(file.path(BASE_DIR, "CountsGAB_names_mergeRawCountsUniquelyMapped.csv"),
                      stringsAsFactors = FALSE)

counts_AB <- counts_AB %>%
  mutate(
    gene_name.x = ifelse(gene_name.x == "" & gene_name.y != "", gene_name.y, gene_name.x),
    gene_name.y = ifelse(gene_name.y == "" & gene_name.x != "", gene_name.x, gene_name.y),
    gene_name.x = ifelse(
      tolower(gene_name.x) == tolower(gene_name.y) & gene_name.x != gene_name.y,
      tolower(gene_name.x), gene_name.x
    ),
    gene_name.y = ifelse(
      tolower(gene_name.x) == tolower(gene_name.y) & gene_name.x != gene_name.y,
      tolower(gene_name.y), gene_name.y
    )
  )

write.csv(counts_AB, file.path(BASE_DIR, "CountsGAB_harmonised.csv"), row.names = FALSE)

# Genes annotated identically in both subgenomes
both_annotated  <- subset(counts_AB, gene_name.x == gene_name.y)
# Genes with divergent or missing annotation in one copy
single_annotated <- subset(counts_AB, gene_name.x != gene_name.y)

write.csv(both_annotated,  file.path(BASE_DIR, "bothGenomesIdRawCountsUniquelyMapped.csv"),  row.names = FALSE)
write.csv(single_annotated, file.path(BASE_DIR, "SingleGenomesId.csv"), row.names = FALSE)


# ============================================================
# SECTION 3: Remove all-zero genes and prepare count matrix
# ============================================================

ohnolog_counts <- read.csv(file.path(BASE_DIR, "bothGenomesIdRawCountsUniquelyMapped.csv"))

numeric_cols   <- unlist(lapply(ohnolog_counts, is.numeric))
ohnolog_counts <- ohnolog_counts[rowSums(ohnolog_counts[, numeric_cols]) > 0, ]

# Save as tab-delimited; DESeq2 expects row names = gene IDs
write.table(ohnolog_counts,
            file.path(BASE_DIR, "bothGenomesIdRawCountsUniquelyMappedFiltered.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)


# ============================================================
# SECTION 4: DESeq2 — model fitting
# ============================================================

sample_table <- read.table(SAMPLETABLE_FILE, header = TRUE, sep = "\t")
rownames(sample_table) <- sample_table$ID

count_matrix <- read.delim(
  file.path(BASE_DIR, "bothGenomesIdRawCountsUniquelyMappedFiltered.txt"),
  header = TRUE, sep = "\t", row.names = 1
)

stopifnot(
  "Column names of count matrix do not match sample table row names" =
    all(colnames(count_matrix) %in% rownames(sample_table)),
  "Column order of count matrix does not match sample table" =
    all(colnames(count_matrix) == rownames(sample_table))
)

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData   = sample_table,
  design    = ~ Stage
)

message(sprintf("Genes before low-count filtering: %d", nrow(dds)))
dds <- dds[rowSums(counts(dds) > MIN_COUNT) >= MIN_SAMPLES, ]
message(sprintf("Genes after low-count filtering:  %d", nrow(dds)))

dds <- DESeq(dds)


# ============================================================
# SECTION 5: Per-stage subgenome bias (Wald tests, A vs B)
# ============================================================
# Each contrast tests whether subgenome A is more highly expressed
# than subgenome B at that stage (positive log2FC = higher in A).

# Stage metadata: internal DESeq2 level name, display label, output file stem
stages <- tibble(
  level = c("eggs", "64", "128", "512", "1K",
            "sphere", "dome", "shield", "Eseg", "Mseg", "Epha", "Lpha"),
  label = c("Unfertilised eggs", "64-cells", "128-cells", "512-cells", "1000-cells",
            "Sphere", "Dome", "Shield",
            "Early segmentation", "Mid segmentation", "Early pharyngula", "Late pharyngula"),
  file  = c("Eggs", "64", "128", "512", "1K",
            "Sphere", "Dome", "Shield", "Eseg", "Mseg", "Epha", "Lpha")
)

deseq2_results <- list()

for (i in seq_len(nrow(stages))) {
  lvl  <- stages$level[i]
  lbl  <- stages$label[i]
  stem <- stages$file[i]
  
  res <- results(dds, contrast = c("Stage",
                                   paste0(lvl, "genomeA"),
                                   paste0(lvl, "genomeB")))
  
  out_csv <- file.path(OUT_DIR, paste0(stem, ".csv"))
  write.csv(res, out_csv)
  
  # Store for downstream use
  deseq2_results[[stem]] <- as.data.frame(res)
  
  # Genes significantly biased towards subgenome A (positive LFC)
  biased_A <- res[!is.na(res$padj) & res$padj <= PADJ_THRESHOLD & res$log2FoldChange >= LFC_THRESHOLD, ]
  biased_A <- biased_A[order(-biased_A$log2FoldChange), ]
  write.csv(biased_A, file.path(OUT_DIR, paste0("BiasedA_", stem, ".csv")))
  
  # Genes significantly biased towards subgenome B (negative LFC)
  biased_B <- res[!is.na(res$padj) & res$padj <= PADJ_THRESHOLD & res$log2FoldChange <= -LFC_THRESHOLD, ]
  biased_B <- biased_B[order(biased_B$log2FoldChange), ]
  write.csv(biased_B, file.path(OUT_DIR, paste0("BiasedB_", stem, ".csv")))
  
  message(sprintf("%-25s  A-biased: %4d   B-biased: %4d",
                  lbl, nrow(biased_A), nrow(biased_B)))
}


# ============================================================
# SECTION 6: VST normalisation and PCA - Fig 2A
# ============================================================

vsd       <- vst(dds)
vst_mat   <- assay(vsd)

write.csv(as.data.frame(vst_mat), file.path(OUT_DIR, "VST_counts_subgenomes.csv"))

# 2D PCA (DESeq2 built-in)
pca_plot <- plotPCA(vsd, intgroup = "Stage") +
  theme(
    panel.background = element_rect(fill = "white", colour = "grey50"),
    panel.grid.major = element_line(colour = "#EAEAEA"),
    panel.grid.minor = element_line(colour = "#EAEAEA")
  )
ggsave(file.path(OUT_DIR, "PCA_subgenomes.pdf"), pca_plot, width = 8, height = 6)

# 3D PCA
pca_matrix <- vst_mat %>%
  t() %>%
  as.matrix()

sample_pca   <- prcomp(pca_matrix)
pc_scores    <- as.data.frame(sample_pca$x)
pc_scores$sample <- rownames(pc_scores)

write.csv(pc_scores, file.path(OUT_DIR, "PCA_scores.csv"))

# Assign colours: 12 stages × 3 replicates × 2 subgenomes (A then B)
pc_scores$colour <- rep(rep(unname(STAGE_COLS), each = 3), times = 2)

open3d()
plot3d(
  pc_scores$PC1, pc_scores$PC2, pc_scores$PC3,
  type = "s", size = 1,
  xlab = "PC1", ylab = "PC2", zlab = "PC3",
  col  = pc_scores$colour
)
legend3d("topleft",
         legend = names(STAGE_COLS),
         col    = unname(STAGE_COLS),
         pch    = 16, cex = 1.2,
         title  = "Developmental stage")
rgl.snapshot(file.path(OUT_DIR, "PCA_3D_subgenomes.png"))


# ============================================================
# SECTION 7: Likelihood ratio test and gene expression clustering
# ============================================================
# The LRT identifies genes whose expression varies significantly
# across all stages simultaneously (more appropriate than pairwise
# Wald tests for multi-group comparisons).

dds_lrt       <- DESeq(dds, test = "LRT", reduced = ~ 1)
lrt_results   <- results(dds_lrt)
lrt_results   <- lrt_results[order(lrt_results$pvalue), ]

write.csv(as.data.frame(lrt_results), file.path(OUT_DIR, "LRT_results.csv"))

# Subset VST matrix to genes significant across stages
sig_genes <- rownames(lrt_results)[
  !is.na(lrt_results$padj) & lrt_results$padj < 0.01
]
sig_mat <- vst_mat[rownames(vst_mat) %in% sig_genes, ]
message(sprintf("Genes expressed (post-filter): %d  |  Stage-variable (LRT): %d",
                nrow(vst_mat), nrow(sig_mat)))

pheatmap(sig_mat, scale = "row",
         show_rownames = FALSE, show_colnames = FALSE,
         filename = file.path(OUT_DIR, "Heatmap_stage_variable_genes.png"))

# Determine optimal cluster number (silhouette criterion)
row_scaled <- t(scale(t(sig_mat)))
cluster_num <- NbClust(row_scaled, distance = "euclidean",
                       min.nc = 2, max.nc = 12,
                       method = "kmeans", index = "silhouette")
message(sprintf("Optimal cluster number (silhouette): %d", cluster_num$Best.nc[1]))

# K-means clustering and ordered heatmap
set.seed(153)
km           <- pheatmap(sig_mat, scale = "row", kmeans_k = N_CLUSTERS,
                         filename = file.path(OUT_DIR, "Heatmap_kmeans.png"))
cluster_df   <- data.frame(Cluster = factor(km$kmeans$cluster))
ordered_mat  <- sig_mat[order(cluster_df$Cluster), ]

pheatmap(ordered_mat, scale = "row",
         annotation_row = cluster_df,
         show_rownames = FALSE, show_colnames = TRUE,
         cluster_rows = FALSE, cluster_cols = FALSE,
         filename = file.path(OUT_DIR, "Heatmap_kmeans_ordered.png"))

# Sample-to-sample distance heatmap
sample_dists <- dist(t(assay(vsd)))
dist_mat     <- as.matrix(sample_dists)
rownames(dist_mat) <- vsd$Stage
colnames(dist_mat) <- NULL

pheatmap(dist_mat,
         clustering_distance_rows = sample_dists,
         clustering_distance_cols = sample_dists,
         filename = file.path(OUT_DIR, "Heatmap_sample_distances.png"))


# ============================================================
# SECTION 8: Alluvial plot — subgenome bias across development - Fig2C
# ============================================================
# Each gene is labelled per stage as Genome-A-biased, Genome-B-biased,
# or Unbiased; the alluvial plot tracks how bias classification
# shifts across developmental stages.

setwd(OUT_DIR)

result_files <- list.files(pattern = "^(Eggs|64|128|512|1K|Sphere|Dome|Shield|Eseg|Mseg|Epha|Lpha)\\.csv$")

label_list <- lapply(result_files, function(f) {
  dat <- read.csv(f)
  data.frame(
    Gene  = dat[, 1],
    Label = ifelse(dat$log2FoldChange >  LFC_THRESHOLD & dat$padj < PADJ_THRESHOLD, "Genome A",
                   ifelse(dat$log2FoldChange < -LFC_THRESHOLD & dat$padj < PADJ_THRESHOLD, "Genome B",
                          "Unbiased")),
    stringsAsFactors = FALSE
  )
})
names(label_list) <- result_files

gene_labels <- Reduce(function(a, b) merge(a, b, by = "Gene", all = TRUE), label_list)
colnames(gene_labels)[-1] <- names(label_list)
gene_labels[is.na(gene_labels)] <- "Unbiased"

write.csv(gene_labels, file.path(OUT_DIR, "SubgenomeBias_allStages.csv"), row.names = FALSE)

# Ordered stage factor for alluvial plot x-axis
stage_order <- c("Eggs.csv", "64.csv", "128.csv", "512.csv", "1K.csv",
                 "Sphere.csv", "Dome.csv", "Shield.csv",
                 "Eseg.csv", "Mseg.csv", "Epha.csv", "Lpha.csv")

long_labels <- gene_labels %>%
  pivot_longer(-Gene, names_to = "Stage", values_to = "Bias") %>%
  mutate(Stage = factor(Stage, levels = stage_order))

alluvial_plot <- ggplot(long_labels,
                        aes(x = Stage, stratum = Bias, alluvium = Gene, fill = Bias)) +
  geom_flow(stat = "alluvium", lode.guidance = "frontback",
            alpha = 0.05, linewidth = 0.05) +
  geom_stratum() +
  scale_fill_manual(values = c(
    "Genome A" = "#A47CB5",
    "Genome B" = "#8BBBBA",
    "Unbiased" = "#667995"
  )) +
  scale_x_discrete(labels = setNames(stages$label, paste0(stages$file, ".csv"))) +
  labs(x = "Developmental stage", y = "Number of ohnolog pairs", fill = "Subgenome bias") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(OUT_DIR, "Alluvial_subgenome_bias.pdf"),
       alluvial_plot, width = 20, height = 8)