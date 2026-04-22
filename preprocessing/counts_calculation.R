#######################################################################################
#                 Prepare inputs for PADRE-projection read counting                    #
#######################################################################################
# Concatenates the two carp-to-carp projection BEDs (aPeaksToB, bPeaksToA) into
# a single BED, converts it to SAF, and prints the featureCounts command line
# that produces `padres_projections_reps.featureCounts.txt` — the main input to
# preprocessing/edgeR_enhancers.R and preprocessing/edgeR_promoters.R.
#
# featureCounts is not called from R (it needs subread + the per-replicate BAMs,
# which are multi-gigabyte). The shell command is emitted to stdout and also
# saved to results/tables/counts_calculation_featurecounts_cmd.txt so the user
# can run it themselves in a subread-enabled environment.
#
# Ported from countsCalculation/stepsCountCalculation_v2.r. The shell steps
# originally documented as comments are promoted to actual file writes and
# `system()` calls where safe (BED -> SAF via awk).
#######################################################################################

suppressPackageStartupMessages({
  library(rtracklayer)
})

source(here::here("scripts", "_helpers.R"))
params <- load_params()
set.seed(params$params$random_seed)

# --- Concatenate the two carp projection BEDs --------------------------------
a_to_b <- import(resolve_input(params$inputs$a_to_b_bed))
b_to_a <- import(resolve_input(params$inputs$b_to_a_bed))
all_projections <- c(a_to_b, b_to_a)

out_bed <- table_path("all_projections.bed")
out_saf <- table_path("all_projections.saf")

export(all_projections, out_bed, format = "BED")

# --- BED -> SAF --------------------------------------------------------------
# SAF columns: GeneID, Chr, Start, End, Strand.
bed <- as.data.frame(all_projections, stringsAsFactors = FALSE)
saf <- data.frame(GeneID = bed$name,
                  Chr    = as.character(bed$seqnames),
                  Start  = bed$start,
                  End    = bed$end,
                  Strand = ".",
                  stringsAsFactors = FALSE)
write.table(saf, out_saf,
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

# --- Emit the featureCounts command ------------------------------------------
cmd <- paste(
  "featureCounts -F SAF -O --fracOverlap 0.2 -T 6 -p --donotsort -s 0",
  sprintf("-a %s", out_saf),
  sprintf("-o %s", table_path("padres_projections_reps.featureCounts.txt")),
  "<path/to/ATAC-seq/*.bam>", sep = " \\\n  ")

cmd_path <- table_path("counts_calculation_featurecounts_cmd.txt")
writeLines(
  c("# Run this in a shell with `subread` installed (e.g. conda install -c bioconda subread).",
    "# Replace the BAM glob with the directory that holds your per-replicate ATAC-seq BAMs.",
    "",
    cmd),
  cmd_path)

message("Wrote BED:  ", out_bed)
message("Wrote SAF:  ", out_saf)
message("Wrote cmd:  ", cmd_path)

print_session_info()
