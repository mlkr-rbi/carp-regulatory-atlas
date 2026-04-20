#######################################################################################
#                    Preparing files to calculate counts                       #
#######################################################################################
# Version: 2
# Created: 28-Oct-2025
# Context: Preparation of bed files to transform to saf and summary of what I did
# Update: Re-run it with the corrected projections after fixing the error with the strands
library(rtracklayer)

# Read projection files
a_peaks_to_b <- import("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/aPeaksToB.bed") # From carp projections
b_peaks_to_a <- import("/home/apardo/Ccarpio/damir_paper/permissiveSet/projections/out_data/bPeaksToA.bed")

all_projections <- c(a_peaks_to_b, b_peaks_to_a)

export(all_projections, "/home/apardo/Ccarpio/damir_paper/permissiveSet/countsCalculation/data/v2/all_projections.bed", format = "BED")

#### Steps:

# 1. Create conda environment: conda create -n subread_env
# 2. Activate environment: conda activate subread_env
# 3. Install subread in the environment: conda install -c bioconda subread
# 4. Prepare projections file in bed format (in this script)
# 5. Transform file to saf format:  awk 'BEGIN{OFS="\t";} {print $4,$1,$2,$3,"."}' /home/apardo/Ccarpio/damir_paper/permissiveSet/countsCalculation/data/v2/all_projections.bed > /home/apardo/Ccarpio/damir_paper/permissiveSet/countsCalculation/data/v2/all_projections.saf
# 6. Read counting in peaks: featureCounts -F SAF -O --fracOverlap 0.2 -T 6 -p --donotsort -s 0 \
#  -a /home/apardo/Ccarpio/damir_paper/permissiveSet/countsCalculation/data/v2/all_projections.saf \
#  -o /home/apardo/Ccarpio/damir_paper/permissiveSet/countsCalculation/data/v2/padres_projections_reps.featureCounts.txt \
#  $(ls /home/Public/damir/CroAGE_data/Cyprinus_carpio_carpio/data/ATAC-seq/*.bam)

