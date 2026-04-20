#######################################################################################
#                               Supplementary Figure 4                                #
#######################################################################################
# Version: 2
# Created: 17-Feb-2026
# Context: Create all plots for Sup figure 4
# Update: Change in labels and remove grids


library(readr)
library(tidyverse)
#BiocManager::install("edgeR")
library(edgeR)
library(EnhancedVolcano)
library(patchwork)

# Create plot path
plot_path <- "/home/apardo/Ccarpio/damir_paper/panels_paper/SupFigure4/plots/v2"

# Load data
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/edgeR/res_all_enh.RData") # DE enhancer results
load("/home/apardo/Ccarpio/damir_paper/permissiveSet/edgeR/res_all_tss.RData") # DE tss results
GR_homology <- readRDS("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/GR_homology.rds") # Homology data

str(res_all_enh)
str(res_all_tss)
str(GR_homology)

# Fixing homology labels
homo_df <- GR_homology %>%
  as.data.frame() %>%
  select(Geneid, homology) %>%
  mutate(homology = ifelse(homology == "Reciprocal overlap", "Homologous PADREs",
                      ifelse(homology == "Projected with overlap", "Homologous PADREs", 
                        ifelse(homology == "Projected without overlap", "Homologous regions", 
                            ifelse(homology == "Not projected", "Singleton PADREs", NA)))))
table(homo_df$homology)
sum(is.na(homo_df$homology)) #0

### Enhancers ###

# New names for stages
names(res_all_enh)
new_stage_names <- c("Dome", "Early somitogenesis", "Late somitogenesis",
                     "Mid somitogenesis", "Prehatch", "Shield")
names(res_all_enh) <- new_stage_names

# Merge homology information with DE data
l_res_homo <- lapply(seq_along(new_stage_names), function(stage) {

  stage_name <- new_stage_names[stage]
  GRstage <- res_all_enh[[stage_name]]

  df <- GRstage %>%
    as.data.frame() %>%
    mutate(Geneid = rownames(.)) %>%
    left_join(homo_df, by = "Geneid")

  return(df)

})

names(l_res_homo) <- names(res_all_enh)
head(l_res_homo[[1]])

# Create Volcano plots

lapply(seq_along(new_stage_names), function(stage) {

stage_name <- new_stage_names[stage]
results <- l_res_homo[[stage_name]]

# Create custom key-value pairs for homology groups
keyvals.colour <- ifelse(results$homology == "Homologous PADREs",  "#33A02C",
                    ifelse(results$homology == "Homologous regions", "#1F78B4", "black"))
keyvals.colour[is.na(keyvals.colour)] <- 'grey' # sanity check. There shouldn't be any, neither black
names(keyvals.colour)[keyvals.colour == '#33A02C'] <- 'Homologous PADREs'
names(keyvals.colour)[keyvals.colour == '#1F78B4'] <- 'Homologous regions'

 plot_name <- paste0("VolcanoPlot_Enh_", stage_name, ".pdf")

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
        title = stage_name,
        subtitle = "Enhancers",
        gridlines.major = FALSE, # remove grid
        gridlines.minor = FALSE)
        ) # remove grid
    dev.off()

})


### TSSs ###

# New names for stages
names(res_all_tss)
new_stage_names <- c("Dome", "Early somitogenesis", "Late somitogenesis",
                     "Mid somitogenesis", "Prehatch", "Shield")
names(res_all_tss) <- new_stage_names

# Merge homology information with DE data
l_res_homo <- lapply(seq_along(new_stage_names), function(stage) {

  stage_name <- new_stage_names[stage]
  GRstage <- res_all_tss[[stage_name]]

  df <- GRstage %>%
    as.data.frame() %>%
    mutate(Geneid = rownames(.)) %>%
    left_join(homo_df, by = "Geneid")

  return(df)

})

names(l_res_homo) <- names(res_all_tss)
head(l_res_homo[[1]])

# Create Volcano plots

lapply(seq_along(new_stage_names), function(stage) {

stage_name <- new_stage_names[stage]
results <- l_res_homo[[stage_name]]

# Create custom key-value pairs for homology groups
keyvals.colour <- ifelse(results$homology == "Homologous PADREs",  "#33A02C",
                    ifelse(results$homology == "Homologous regions", "#1F78B4", "black"))
keyvals.colour[is.na(keyvals.colour)] <- 'grey' # sanity check. There shouldn't be any, neither black
names(keyvals.colour)[keyvals.colour == '#33A02C'] <- 'Homologous PADREs'
names(keyvals.colour)[keyvals.colour == '#1F78B4'] <- 'Homologous regions'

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
        title = stage_name,
        subtitle = "TSSs",
        gridlines.major = FALSE, # remove grid
        gridlines.minor = FALSE)
        ) # remove grid
    dev.off()

})

save.image("/home/apardo/Ccarpio/damir_paper/panels_paper/SupFigure4/SupFig4_v2.RData")
