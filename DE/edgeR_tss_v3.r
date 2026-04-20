#######################################################################################
#                           EdgeR differential expression analysis                    #
#######################################################################################
# Version: 3
# Created: 30-Oct-2025
# Context: EdgeR differential expression analysis for overlapping and non-overlapping promoters
# Update: Color volcanoPlot by homology

library(readr)
library(tidyverse)
#BiocManager::install("edgeR")
library(edgeR)
library(EnhancedVolcano)
library(patchwork)

# Plot path
plot_path <- "/home/apardo/Ccarpio/damir_paper/permissiveSet/edgeR/plots/promoters_v3"

# Counts data
peaks <- read_tsv("/home/apardo/Ccarpio/damir_paper/permissiveSet/data/consensus_peaks.mRp.clN.featureCounts.txt", comment = "#")
projections <- read_tsv("/home/apardo/Ccarpio/damir_paper/permissiveSet/countsCalculation/data/v1/padres_projections_reps.featureCounts.txt", comment = "#")

peaks
projections

# Preparing datasets
enumerated_stages_peaks <- paste0(c("06_", "04_", "01_", "03_", "04_", "02_", 
                                    "05_","03_", "05_", "02_",  "06_","02_",
                                    "01_", "03_", "05_", "06_", "04_", "01_") ,
                                             str_remove(basename( #basename takes just the filename from a path
                                               colnames(peaks)[7:24]), ".mLb.clN.bam"))

enumerated_stages_proj <- paste0(c("02_", rep("03_", 3), rep("02_",2), rep(c("01_", "05_", "04_", "06_"), each=3)) ,
                                             str_remove(basename( #basename takes just the filename from a path
                                               colnames(projections)[7:24]), ".mLb.clN.sorted.bam"))
                              
colnames(peaks)[7:24] <- enumerated_stages_peaks
colnames(projections)[7:24] <- enumerated_stages_proj

peaks <- relocate(peaks, c(colnames(peaks)[1:6], sort(enumerated_stages_peaks))) # change column order
projections <- relocate(projections, c(colnames(projections)[1:6], sort(enumerated_stages_proj))) # change column order

peaks$id <- paste0("peak_", str_remove(peaks$Geneid, "Interval_"))
projections$id <- paste0("proj_", str_remove(projections$Geneid, "Interval_"))

peaks <- peaks %>% as.data.frame()
projections <- projections %>% as.data.frame()

rownames(peaks) <- peaks$id
rownames(projections) <- projections$id

head(peaks)
head(projections)

nrow(peaks)
nrow(projections)

peaks <- peaks %>%
  filter(Geneid %in% projections$Geneid)

# PADREs data for filtering
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/data/padres_classes.RData")
padres
names(padres)
names(padres) <- c("01_Late_blastula", "03_Early_segmentation",  "05_Late_segmentation",
                   "04_Mid_segmentation", "06_Prehatching", "02_Gastrula")
table(padres[[1]]$name)
# EdgeR analysis for each stage
res_all <- lapply(seq_along(padres), function(stage) {

stage_name <- names(padres)[stage]

padres_stage <- padres[[stage_name]] %>% # Filter promoters from each stage
        as.data.frame() %>%
        dplyr::select(Geneid, name) %>%
        filter(name == "TssA1" | name == "TssA2")

projections_stage <- projections %>%
                        filter(Geneid %in% padres_stage$Geneid) # Filter promoters

peaks_stage <- peaks %>%
                filter(Geneid %in% projections_stage$Geneid)

rownames(peaks_stage) <- peaks_stage$Geneid
rownames(projections_stage) <- projections_stage$Geneid

peakCounts <- peaks_stage[, str_detect(colnames(peaks_stage), stage_name)]
projCounts <- projections_stage[, str_detect(colnames(projections_stage), stage_name)]

peakCounts <- peakCounts %>% dplyr::rename_with(~ paste0(.x, "_peak"))
projCounts <- projCounts %>% dplyr::rename_with(~ paste0(.x, "_proj"))

all(rownames(peakCounts) == rownames(projCounts))

projCounts <- projCounts[rownames(peakCounts), ] # reorder projection rownames to match the order in peaks 

all(rownames(peakCounts) == rownames(projCounts))

counts <- cbind(peakCounts, projCounts) # Counts matrix

# Prepare feature dataset
coldata <- data.frame(id = colnames(counts),
                      replicate = NA,
                      class= NA)

coldata <- coldata %>% 
            mutate(replicate = ifelse(str_detect(id, "R1"), "R1",
                                  ifelse(str_detect(id, "R2"), "R2",
                                    ifelse(str_detect(id, "R3"), "R3", NA))),
                    replicate = factor(replicate),
                   class = ifelse(str_detect(id, "peak"), "peak",
                              ifelse(str_detect(id, "proj"), "projection", NA)),
                   class = factor(class, levels = c("peak", "projection")))
rownames(coldata) <- coldata$id
coldata <- coldata[, c("replicate", "class")]

# Create DGEList object
y <- DGEList(counts=counts)
nrow(y$counts) 
y$samples

# Factors
replicate <- coldata$replicate
class <- coldata$class

# Design
design <- model.matrix(~ replicate + class, data = coldata)

# Filter low count peaks
keep <- filterByExpr(y,  group=class, min.count  = 5) # Filter peaks with at least 5 counts per library
sum(keep == T) 
y <- y[keep, , keep.lib.sizes=FALSE] # keep.lib.sizes=FALSE --> To recalculate the library sizes

lowCounts <- counts[keep == F, ]
head(lowCounts)
highCounts <- counts[keep == T, ]
head(highCounts)

# Normalize
y <- normLibSizes(y)
y$samples
 
# Explore data
plot_name <- paste0("MDS_TSS_", stage_name, ".pdf")
pdf(file.path(plot_path, plot_name), height = 5, width = 7)
#httpgd::hgd()
plotMDS(y, cex = 0.5) # We can see how the first dimension separates peaks from projections
dev.off()

# Estimate dispersion
y <- estimateDisp(y, design)
y$common.dispersion

plot_name <- paste0("Dispersion_TSS_", stage_name, ".pdf")
pdf(file.path(plot_path, plot_name), height = 5, width = 7)
#httpgd::hgd()
plotBCV(y)
dev.off()

# Differential expression
fit <- glmFit(y, design)

lrt <- glmLRT(fit) # Likelyhood ratio test
topTags(lrt)

colnames(design) #glmLRT has conducts the test for the last coefficient in the linear model --> peak vs projection

o <- order(lrt$table$PValue)
cpm(y)[o[1:10],] # counts per million for the genes with higher differential expression

summary(decideTests(lrt)) # significance threshold at adjusted p-values (FDR) = 0.05

plot_name <- paste0("MAplot_TSS_", stage_name, ".pdf")
pdf(file.path(plot_path, plot_name), height = 5, width = 7)
#httpgd::hgd()
plotMD(lrt, cex = 0.3, main = "MA plot TSS")
abline(h=c(-2, 2), col="black", lty = "dashed")
dev.off()

res <- topTags(lrt, n=Inf)$table

    return(res)
})

names(res_all) <- names(padres)

head(res_all[[1]])

t_res_all <- lapply(seq_along(padres), function(stage) {

stage_name <- names(padres)[stage]

results <- res_all[[stage_name]]%>%
    as.data.frame() %>%
    mutate(
      Geneid = rownames(.),
      category = ifelse(FDR <= 0.05 & logFC <= -2, "Less accessible chrom",
                 ifelse(FDR <= 0.05 & logFC >= 2, "More accressible chrom", "NotSigDif")))

t_res1 <- as.data.frame(table(results$category)) %>%
  dplyr::rename(significance = Var1) 

t_res2 <- t_res1 %>%
  mutate(total_sum = sum(Freq)) %>%
  group_by(significance) %>%
  summarise(perc = round(Freq/total_sum*100, 1))

t_res <- t_res1 %>% 
          inner_join(t_res2, by = "significance") %>%
          mutate(label = paste0(Freq, "(", perc, "%)"))

    return(t_res)

})

# Export results for plotting heatmaps
res_all_tss <- res_all
save(res_all_tss, file = "/home/apardo/Ccarpio/damir_paper/permissiveSet/edgeR/res_all_tss.RData")

# Change format for plot
names(t_res_all) <- names(res_all)
t_res_all <- do.call(rbind, t_res_all)
t_res_all <- t_res_all %>%
  mutate(stage = rownames(.),
         stage = gsub("\\..*$", "", stage)) %>%
  arrange(stage)


# Save res_all object for new mirror plots
subgenome_info <- padres[[1]] %>%
  as.data.frame() %>%
  dplyr::select(Geneid, subgenome)

l_res_all_tss <- do.call(rbind, res_all_tss)
mirror_data_tss <- l_res_all_tss %>%
  mutate(stage = rownames(.),
         stage = gsub("\\..*$", "", stage),
         Geneid = gsub(".*\\.", "", rownames(.)),
         category = ifelse(FDR <= 0.05 & logFC <= -2, "Less accessible chrom",
                 ifelse(FDR <= 0.05 & logFC >= 2, "More accressible chrom", "NotSigDif"))) %>%
  left_join(subgenome_info, by = "Geneid")

saveRDS(mirror_data_tss, file = "/home/apardo/Ccarpio/damir_paper/permissiveSet/edgeR/output_data/mirror_data_tss.rds")


# Create a stacked bar plot
paper_colors <- c("#1F78B4",   "#33A02C", "#FF7F00")

png(file.path(plot_path, "barplot_resultsTSS.png"))
ggplot(t_res_all, aes(x = stage, y = Freq, fill = significance, label = label)) +
  geom_bar(stat = "identity") +
  labs(
    title = "Differential expression of promoters across developmental stages (edgeR)",
    x = "Stages",
    y = "Peaks") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  scale_fill_manual(values = paper_colors) +  
  geom_text(size = 3, position = position_stack(vjust = 0.5)) 
dev.off()

pdf(file.path(plot_path, "barplot_resultsTSS.pdf"), height = 5, width = 7)
ggplot(t_res_all, aes(x = stage, y = Freq, fill = significance, label = label)) +
  geom_bar(stat = "identity") +
  labs(
    title = "Differential expression of promoters across developmental stages (edgeR)",
    x = "Stages",
    y = "Peaks") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  scale_fill_manual(values = paper_colors) +  
  geom_text(size = 3, position = position_stack(vjust = 0.5)) 
dev.off()

# Load homology data for coloring
GR_homology <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/GR_homology.rds")
homo_df <- GR_homology %>%
  as.data.frame() %>%
  select(Geneid, homology) %>%
  mutate(homology = ifelse(homology == "Reciprocal overlap", "Overlapping",
                      ifelse(homology == "Projected with overlap", "Overlapping", 
                        ifelse(homology == "Projected without overlap", "Non-overlapping", homology))))

# Merge homology information with DE data
l_res_homo <- lapply(seq_along(padres), function(stage) {

  stage_name <- names(padres)[stage]
  GRstage <- res_all[[stage_name]]

  df <- GRstage %>%
    as.data.frame() %>%
    mutate(Geneid = rownames(.)) %>%
    left_join(homo_df, by = "Geneid")

  return(df)

})

names(l_res_homo) <- names(padres)

# Volcano Plots

lapply(seq_along(padres), function(stage) {

stage_name <- names(padres)[stage]
results <- l_res_homo[[stage_name]]

# Create custom key-value pairs for homology groups
keyvals.colour <- ifelse(results$homology == "Overlapping",  "#33A02C",
                    ifelse(results$homology == "Non-overlapping", "#1F78B4", "black"))
keyvals.colour[is.na(keyvals.colour)] <- 'grey' # sanity check. There shouldn't be any, neither black
names(keyvals.colour)[keyvals.colour == '#33A02C'] <- 'Overlapping'
names(keyvals.colour)[keyvals.colour == '#1F78B4'] <- 'Non-overlapping'


 plot_name <- paste0("VolcanoPlot_TSS_", stage_name, ".pdf")

    pdf(file.path(plot_path, plot_name), height = 7, width = 7)
  print(EnhancedVolcano(results,
        lab = rep('', nrow(results)),
        x = 'logFC',
        y = 'FDR',
        FCcutoff = 2,
        pCutoffCol = 'FDR',
        pCutoff = 0.05,
        pointSize = 0.5,
        colCustom = keyvals.colour,
        labSize = 3,
        title = paste0(stage_name, " Promoters")))
    dev.off()

})

# Mirror barplots

paper_colors <- c("#A6CEE3",  "#B2DF8A",  "#FB9A99" ,  "#FF7F00",   "#6A3D9A",   "#CAB2D6" )

n_plot <- t_res_all %>%
    group_by(stage) %>%
    summarise(N = sum(Freq))

less_acces <- t_res_all %>%
    filter(significance == "Less accessible chrom") %>%
    select(stage, perc)

# Ensure consistent ordering for all three plots
levels_order <- rev(unique(n_plot$stage))  # reverse for flipped barplot

n_plot$stage <- factor(n_plot$stage, levels = levels_order)
less_acces$stage <- factor(less_acces$stage, levels = levels_order)

# Modify plot1 to have negative values
n_plot$N <- -n_plot$N


p1 <- ggplot(n_plot, aes(x = stage, y = N, fill = stage)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_y_continuous(labels = abs) +
  theme_minimal() +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none",
        plot.title = element_text(size = 7))+
        #plot.margin = margin(5, 0.5, 5, 5))+
  labs(title = "N projected promoters")+
  scale_fill_manual(values = paper_colors) 

p2 <- ggplot(less_acces, aes(x = stage, y = perc, fill = stage)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_minimal() +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none",
        plot.title = element_text(size = 7)) +
        #plot.margin = margin(5, 5, 5, 0.5)) +
  labs(title = "% projected promoters with less accessible chromatin",
     y = "%")+
  scale_fill_manual(values = paper_colors) 

  # Create a dummy plot with just the stage names
label_df <- data.frame(stage = factor(levels_order, levels = levels_order), dummy = 1)

label_plot <- ggplot(label_df, aes(x = stage, y = dummy)) +
  geom_blank() +  # triggers axis drawing
  coord_flip() +
  theme_minimal() +
  scale_y_continuous(limits = c(0, 2)) +  # ensures space
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks = element_blank(),
    axis.text.y = element_text(size = 8, hjust = 0.5)  # ✅ this shows the labels
  )

png(file.path(plot_path, "mirrorBarplotsTSS.png"))
#httpgd::hgd()
p1 + p2
dev.off()

plot_name <- "mirrorBarplotsTSS.pdf"
pdf(file.path(plot_path, plot_name), height = 7, width = 9)
(p1 + label_plot + p2) +
  plot_layout(ncol = 3, widths = c(1, 0.001, 1)) 
dev.off()



# Mirror plots by genome
subgenome_info <- padres[[1]] %>%
  as.data.frame() %>%
  dplyr::select(Geneid, subgenome)
 
tss_stage_genome <- lapply(names(padres), function(stage) {
tss_stage <- tss_de[[stage]] %>%
  left_join(subgenome_info, by = "Geneid")
 
return(tss_stage)
})
 
names(tss_stage_genome) <- names(padres)
tss_de_genome <- do.call(rbind, tss_stage_genome)
tss_de_genome <- tss_de_genome %>%
  mutate(stage = rownames(.),
         stage = gsub("\\..*$", "", stage)) %>%
  group_by(stage, subgenome, de) %>%
  dplyr::summarise(N = dplyr::n()) %>%
  ungroup() %>%
  mutate(flag = paste0(stage, "_", subgenome))
 
tss_genome <- tss_de_genome %>%
  group_by(stage, subgenome) %>%
  summarise(N_total = sum(N)) %>%
  ungroup()%>%
  mutate(flag = paste0(stage, "_", subgenome))
 
tss_perc <- tss_de_genome %>%
  left_join(tss_genome[, c("flag", "N_total")], by = "flag") %>%
  mutate(perc = round(N/N_total*100, 1)) %>%
  filter(de == "Less accessible chrom")
 
# Ensure consistent ordering for all three plots
levels_order <- rev(unique(tss_genome$stage))  # reverse for flipped barplot
 
tss_genome$stage <- factor(tss_genome$stage, levels = levels_order)
tss_perc$stage <- factor(tss_perc$stage, levels = levels_order)
tss_genome$subgenome <- factor(tss_genome$subgenome, levels = c("A", "B"))
tss_perc$subgenome <- factor(tss_perc$subgenome, levels = c("A", "B"))
# Modify plot1 to have negative values
tss_genome$N_total <- -tss_genome$N_total
 
p1 <- ggplot(tss_genome, aes(x = stage, y = N_total, fill = subgenome)) +
  geom_bar(stat = "identity", position = "dodge") +
  coord_flip() +
  scale_y_continuous(labels = abs) +
  theme_minimal() + 
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none",
        plot.title = element_text(size = 7))+
        #plot.margin = margin(5, 0.5, 5, 5))+
  labs(title = "N projected tss")+
  scale_fill_manual(values = c(
      "A" = "#9b7cb5ff",
      "B" = "#69b3a2"
    ))
 
p2 <- ggplot(tss_perc, aes(x = stage, y = perc, fill = subgenome)) +
  geom_bar(stat = "identity", position = "dodge") +
  coord_flip() +
  theme_minimal() +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        plot.title = element_text(size = 7)) +
        #plot.margin = margin(5, 5, 5, 0.5)) +
  labs(title = "% projected tss with less accessible chromatin",
     y = "%")+
  scale_fill_manual(values = c(
      "A" = "#9b7cb5ff",
      "B" = "#69b3a2"
    ))
 
  # Create a dummy plot with just the stage names
label_df <- data.frame(stage = factor(levels_order, levels = levels_order), dummy = 1)
 
label_plot <- ggplot(label_df, aes(x = stage, y = dummy)) +
  geom_blank() +  # triggers axis drawing
  coord_flip() +
  theme_minimal() +
  scale_y_continuous(limits = c(0, 2)) +  # ensures space
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks = element_blank(),
    axis.text.y = element_text(size = 8, hjust = 0.5)  # ✅ this shows the labels
  )
 
 
plot_name <- "mirrorBarplotsTSS_subgenome.pdf"
pdf(file.path(plot_path, plot_name), height = 7, width = 9)
(p1 + label_plot + p2) +
  plot_layout(ncol = 3, widths = c(1, 0.001, 1))
dev.off()