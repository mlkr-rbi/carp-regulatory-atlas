# Reproducible repository — full restructure (Figures 3–5 + supplementary + preprocessing)

## Context

The manuscript in [manuscript/](manuscript/) describes non-coding regulatory elements in allotetraploid *Cyprinus carpio*. The R scripts that built every figure and supplementary figure are currently scattered across [FiguresTablesAlba/](FiguresTablesAlba/), [DE/](DE/), [Projections/](Projections/), [countsCalculation/](countsCalculation/), and the repo root, with hardcoded absolute paths to a lab server (`/home/apardo/...`, `/home/Public/...`). The goal is to restructure everything under the layout in [CLAUDE.md](CLAUDE.md) so a reader can clone, run `renv::restore()`, optionally edit `params/params.yaml`, and regenerate each figure with a single `Rscript`.

**Numbering sanity check**: [FiguresTablesAlba/Figure3_v2.r](FiguresTablesAlba/Figure3_v2.r) still uses internal `Figure2` identifiers — legacy naming. `manuscript/New Figure3_v9.pptx` confirms it corresponds to manuscript **Figure 3**. No R scripts exist for Figures 1 or 2 (likely schematics).

**Confirmed decisions**: data hosted on data.genereg.net (same host already used for `prim5_cPADREs.bed`); ship both pre-computed RDS and the preprocessing scripts that build them; full repo scope (main + supplementary figures + counts calculation + projections); **skip Gviz browser panels** — instead emit the target genomic coordinates to a TSV so users can paste them into UCSC/IGV themselves; **statistical tests reported in the Results section are first-class code** — each test lives in a runnable script under `scripts/stats/` that writes its numbers to `results/tables/`, so the reviewer can audit every p-value in the paper.

---

## Required inputs per figure

Tags: **[hub URL]** = already publicly hosted under the UCSC track hub at `https://trackhub2.genereg.net/Carp_hub/GCA_905221575.1/` (confirmed against its `trackDb.txt`); **[URL]** = already hosted elsewhere (Ensembl, danio-code-dcc, zel.irb.hr, data.genereg.net PADREs); **[new URL]** = still needs uploading, target `http://data.genereg.net/damir/CarpDevMaps/...`; **[local]** = ships in-repo.

### Inventory of what is already on the track hub

This is a near-complete data depot for Figures 3/4/5 already — pointing `params.yaml` at the hub URLs eliminates most of the re-hosting burden. Notably: **ChromHMM dense BEDs are already bigBed (`bbi/ChromHMM/CRHMM/S{stage}_CRHMMdense.bb`)** and **PADREs are already bigBed (`bbi/ChromHMM/PADREs/S{stage}_PADREs.bb`)**. No conversion work needed for those.

| Script reference | Trackhub bigDataUrl (relative to hub root) |
|---|---|
| `Late_blastula_R1.mLb.clN.bigWig` (Dome ATAC) | `bbi/ATACseq/S15_Dome_REP1.bw` |
| `Gastrula_R1.mLb.clN.bigWig` (Shield ATAC) | `bbi/ATACseq/S19_Shield_REP1.bw` |
| `Early_segmentation_R1.mLb.clN.bigWig` | `bbi/ATACseq/S23_EarlySom_REP1.bw` |
| `Mid_segmentation_R1.mLb.clN.bigWig` | `bbi/ATACseq/S27_MidSom_REP1.bw` |
| `Late_segmentation_R1.mLb.clN.bigWig` | `bbi/ATACseq/S28_LateSom_REP1.bw` |
| `Prehatching_R1.mLb.clN.bigWig` | `bbi/ATACseq/S33_Prehatch_REP1.bw` |
| `Dome/Shield/ES/MS/LS/PH_K4me3_Rep1.bigWig` | `bbi/ChIPseq/K4me3/S{15,19,23,27,28,33}_*_K4me3_REP1.bw` |
| `Dome/Shield/ES/MS/LS/PH_K27ac_Rep1.bigWig` | `bbi/ChIPseq/K27ac/S{15,19,23,27,28,33}_*_K27ac_REP1.bw` |
| `Dome/Shield/ES/MS/LS/PH_K27me3_Rep1.bigWig` | `bbi/ChIPseq/K27me3/S{15,19,23,27,28,33}_*_K27me3_REP1.bw` (note: EarlySom K27me3 has only REP2 in the hub — adjust accordingly) |
| `carp_croage_phastCons.bigWig` | `bbi/CompGen/carp_croage_phastCons.bw` |
| `{stage}_10_dense.bed` (ChromHMM) | `bbi/ChromHMM/CRHMM/S{stage}_CRHMMdense.bb` — **already bigBed** |
| PADRE coordinates by stage | `bbi/ChromHMM/PADREs/S{stage}_PADREs.bb` — **already bigBed** |
| Ensembl 113 carp GTF / bigGenePred | `Cyprinus_carpio_carpio.Cypcar_WagV4.0.113.genePred.bb` (hub); full GTF from Ensembl 113 FTP |
| RNA-seq per-replicate bigWigs (any future fig) | `bbi/RNAseq/S{stage}_{name}_REP{n}.{fwd,rev}.bw` |
| CAGE CTSS bigWigs (per stage, per strand) | `http://zel.irb.hr/PublicFiles/trackHubs/Ccarpio_CAGE/Cypcar_WagV4.0/CTSS/{stage}_{plus,minus}.bw` |
| Alignment MAFs (both subgenomes × 10 vrt) | `bbi/CompGen/Carp{A,B}ref_11vrtMAF.bb` |

**One mismatch to watch**: the scripts load the nf-core merged-library outputs (`*.mLb.clN.bigWig`), while the hub exposes per-replicate tracks (`S15_Dome_REP1.bw`, `REP2`, `REP3`). REP1 is the first biological replicate's merged-library file and should reproduce the paper's heatmaps, but this is a choice point — either repoint to `REP1` on the hub (simple, already public) or upload the merged `*.mLb.clN.bigWig` under `data.genereg.net/damir/CarpDevMaps/` (exact match to the submitted version). Recommend REP1 for now, flag for user confirmation.

### Still needs uploading (`[new URL]` items)

Everything below is not on the hub and must go to `data.genereg.net/damir/CarpDevMaps/` (or equivalent):

- `emissions_10.txt` (ChromHMM emission matrix — Fig 3A)
- `carpCAGEexp.rds` (CAGEr object — Fig 3E)
- `consensus_padresPermissive.featureCounts.txt`, `consensus_projections_merged.featureCounts.txt`, `consensus_peaks.mRp.clN.featureCounts.txt`
- `CarpChromosomeSubgenomes.xlsx`
- `padres_classes.RData`, `df_proj.RData`, `GR_homology.rds`, `peaks_homology.rds`, `padres.RData`, `GO_env.RData`
- `mirror_data_enh.rds`, `mirror_data_tss.rds`, `res_all_enh.RData`, `res_all_tss.RData` (edgeR outputs — Fig 4f + SupFig 4; alternatively, ship the preprocessing scripts and let users regenerate from featureCounts)
- `aPeaksToB.bed`, `bPeaksToA.bed`, `aPeaksToZf.bed`, `bPeaksToZf.bed` (convert to `.bb` during upload — coord-only)
- `aPeaksToZf_Lsomites_10.rds`, `bPeaksToZf_Lsomites_10.rds` (only needed if Fig 5d browser coord TSV wants per-stage projections)
- `a_all_fields.tsv`, `b_all_fields.tsv`
- `all_projections.bed` / `.saf` (preprocessing pipeline) — convert `.bed` to `.bb`

### Figure 3 — [FiguresTablesAlba/Figure3_v2.r](FiguresTablesAlba/Figure3_v2.r)

| Key | File | Type | Source | Panel |
|---|---|---|---|---|
| `chromhmm_emissions` | `emissions_10.txt` | TSV | **[new URL]** | 3A |
| `chromhmm_dense_bb` | 6 × `S{stage}_CRHMMdense.bb` | bigBed 9 | **[hub URL]** | 3B–D, browser |
| `atac_bigwigs` | 6 × stage `S{stage}_REP1.bw` | bigWig | **[hub URL]** | 3B, browser |
| `chip_bigwigs` | 18 × stage × {K4me3, K27ac, K27me3} REP1 | bigWig | **[hub URL]** | 3B, browser |
| `phastcons_bigwig` | `carp_croage_phastCons.bw` | bigWig | **[hub URL]** | 3F |
| `cage_rds` | `carpCAGEexp.rds` | RDS (CAGEr) | **[new URL]** | 3E |
| `cage_bigwigs_alt` | per-stage CTSS `{plus,minus}.bw` | bigWig | **[URL]** zel.irb.hr | 3E alt path |
| `padres_counts` | `consensus_padresPermissive.featureCounts.txt` | TSV | **[new URL]** | 3G |
| `subgenome_xlsx` | `CarpChromosomeSubgenomes.xlsx` | XLSX | **[new URL]** | all |
| `annotation_gtf_carp` | `Cyprinus_carpio_carpio.Cypcar_WagV4.0.113.gtf` | GTF | **[URL]** Ensembl 113 | browser coords |
| `bsgenome_carp` | `BSgenome.Ccarpio.Ensembl.WagV4.0` | R package | Bioconductor / local | seq access |

### Figure 4 — [FiguresTablesAlba/Figure4_v3.r](FiguresTablesAlba/Figure4_v3.r) (+ folded-in 4f helpers)

| Key | File | Type | Source | Panel |
|---|---|---|---|---|
| `padres_classes_rdata` | `padres_classes.RData` | RData | **[new URL]** | 4b, 4c |
| `df_proj_rdata` | `df_proj.RData` | RData | **[new URL]** | 4c |
| `gr_homology_rds` | `GR_homology.rds` | RDS | **[new URL]** | 4b |
| `a_to_b_bb` | `aPeaksToB.bb` (converted) | bigBed 6 | **[new URL]** | 4c |
| `b_to_a_bb` | `bPeaksToA.bb` (converted) | bigBed 6 | **[new URL]** | 4c |
| `atac_mid_bigwig` | `S27_MidSom_REP1.bw` | bigWig | **[hub URL]** | 4c |
| `chromhmm_dense_bb` | 6 × `S{stage}_CRHMMdense.bb` | bigBed 9 | **[hub URL]** | 4d, 4e |
| `padres_counts` | `consensus_padresPermissive.featureCounts.txt` | TSV | **[new URL]** | 4d, 4e |
| `projection_counts` | `consensus_projections_merged.featureCounts.txt` | TSV | **[new URL]** | 4d, 4e |
| `mirror_enh_rds` | `mirror_data_enh.rds` (from edgeR_enh pipeline) | RDS | **[new URL]** | 4f |
| `mirror_tss_rds` | `mirror_data_tss.rds` (from edgeR_tss pipeline) | RDS | **[new URL]** | 4f |
| `go_env_rdata` | `GO_env.RData` (rGREAT results) | RData | **[new URL]** | 4g |
| `subgenome_xlsx` | `CarpChromosomeSubgenomes.xlsx` | XLSX | **[new URL]** | all |

Small summary TSVs that ship **[local]** in the repo root and act as cached fallback (behind `use_cached_summary: true`): [Figure4b_totals.tsv](Figure4b_totals.tsv), [Figure4d_JSD_heatmap.tsv](Figure4d_JSD_heatmap.tsv), [Figure4e_JSD_divergence.tsv](Figure4e_JSD_divergence.tsv), [Figure4f_homeologous_PADREs_regions.tsv](Figure4f_homeologous_PADREs_regions.tsv).

### Figure 5 — [FiguresTablesAlba/Figure5_v2.r](FiguresTablesAlba/Figure5_v2.r) (panels 5b, 5c only)

**Porting caveat — only lines 1–594 of `Figure5_v2.r` are live code.** Lines 595–819 reference variables `matrices_by_subgenome` and `l_peaks` that are never assigned in the file; the only definitions sit in a commented-out block (lines 682–708) that depended on a pre-loaded workspace (`Fig5.RData`) not shipped with the repo. Those trailing lines throw `object not found` if run end-to-end and do not produce any panel visible in `manuscript/Figure5_v4.pptx`. Everything shown in the figure is produced in lines 1–594 (panel 5b bar chart + heatmaps + metaplots; panel 5c A- and B-subgenome heatmaps and score plots). Drop lines 595–819 during the port. The 5d browser panel (SOX2 loci) is handled separately — coordinates emitted to a TSV, no Gviz.

| Key | File | Type | Source | Panel |
|---|---|---|---|---|
| `peaks_homology_rds` | `peaks_homology.rds` | RDS | **[new URL]** | 5b |
| `a_to_zf_bb` | `aPeaksToZf.bb` (converted) | bigBed 6 | **[new URL]** | 5c |
| `b_to_zf_bb` | `bPeaksToZf.bb` (converted) | bigBed 6 | **[new URL]** | 5c |
| `a_all_fields_tsv` | `a_all_fields.tsv` | TSV | **[new URL]** | 5c |
| `b_all_fields_tsv` | `b_all_fields.tsv` | TSV | **[new URL]** | 5c |
| `padres_classes_rdata` | `padres_classes.RData` | RData | **[new URL]** | 5c |
| `zf_atac_mid_bigwig` | Skarmeta ZF ATAC mid somites | BigWig | **[URL]** danio-code-dcc | 5c |
| `carp_atac_mid_bigwig` | `S27_MidSom_REP1.bw` | bigWig | **[hub URL]** | 5c |

Panel **5d is NOT regenerated by R**. Instead, `scripts/figure_5.R` writes `results/tables/figure_5d_browser_coordinates.tsv` with the SOX2 loci coordinates — user loads these into UCSC/IGV manually. Extracted from [IGV_screenshotFig5_v3.r](FiguresTablesAlba/IGV_screenshotFig5_v3.r):

| Genome | Region | Gene | Transcript |
|---|---|---|---|
| Carp A (CypCar WagV4.0) | `CAJNDQ010000044.1:17,418,708-17,450,509` | SOX2 | ENSCCRG00000081265 |
| Carp B (CypCar WagV4.0) | `CAJNDQ010000006.1:4,046,200-4,076,268` | SOX2 | ENSCCRG00000054914 |
| Zebrafish GRCz11 | `22:37,320,896-37,351,967` | sox2 | ENSDART00000104493 |

Recommended public tracks to load (same ones the paper used):
- Carp ATAC Mid somites (new URL) + carp ChromHMM dense bed (new URL) + Carp Ensembl 113 GTF
- ZF ATAC Mid somites (danio-code-dcc URL, already public) + `prim5_cPADREs.bed` (data.genereg.net) + Ensembl GRCz11.113 GTF

### Supplementary Figure 3 — [FiguresTablesAlba/SupFig3.r](FiguresTablesAlba/SupFig3.r)

Same input set as Figure 3 (ChromHMM dense beds, ATAC/ChIP bigWigs, CAGE RDS, PADRE counts, subgenome xlsx, Ensembl carp GTF). No new inputs needed. Browser panels (Gviz) skipped — coordinates emitted to `results/tables/sup_figure_3_browser_coordinates.tsv`.

### Supplementary Figure 4 — [FiguresTablesAlba/SupFig4_v2.r](FiguresTablesAlba/SupFig4_v2.r)

| Key | File | Type | Source |
|---|---|---|---|
| `res_all_enh_rdata` | `res_all_enh.RData` (all-stage edgeR) | RData | **[new URL]** |
| `res_all_tss_rdata` | `res_all_tss.RData` (all-stage edgeR) | RData | **[new URL]** |
| `gr_homology_rds` | `GR_homology.rds` | RDS | **[new URL]** |

These are extra outputs of the same edgeR pipeline that produces the Figure 4f `mirror_data_*.rds`.

### Preprocessing / counts-calculation inputs (for `preprocessing/` scripts)

| Key | File | Type | Source |
|---|---|---|---|
| `atac_bams` | 18 × carp ATAC `*.bam` (6 stages × 3 reps, approx) | BAM | **[new URL]** — heavy; may be left optional |
| `consensus_peak_counts` | `consensus_peaks.mRp.clN.featureCounts.txt` | TSV | **[new URL]** |
| `padres_proj_counts` | `padres_projections_reps.featureCounts.txt` | TSV | **[local]** [countsCalculation/](countsCalculation/) |
| `all_projections_bed` | `all_projections.bed` / `.saf` | BED / SAF | **[local]** [countsCalculation/](countsCalculation/) |

---

## Statistical tests to ship as runnable code

Tests called out verbatim in the manuscript Results (`manuscript/Nat Ecol Evol_Carp_DevMaps_Manuscript_V4.docx`, lines 134–604). Each gets a self-contained script under `scripts/stats/` that reads the same inputs as the corresponding figure script and writes numeric results to `results/tables/`. The figure script sources or re-runs the relevant stats script so the reported numbers always come from code, not a lab notebook.

| Manuscript passage | Test | Current status in repo | Target script |
|---|---|---|---|
| Results §Fig 2, L217 | Likelihood-ratio test for DE across stages (36054/38114 genes, >10 counts) | Not yet codified | `scripts/stats/figure_2_lrt_stages.R` |
| Results §Fig 4d,e | Jensen–Shannon divergence of PADRE TPMs between homeologs across stages | Implemented inside [FiguresTablesAlba/Figure4_v3.r](FiguresTablesAlba/Figure4_v3.r) (lines ~867–966) | folded into `scripts/figure_4.R`, matrix saved to `results/tables/figure_4_jsd_*.tsv` |
| Results §Fig 4f, L437–448 | Binomial GLM: `cbind(specific, non_specific) ~ stage_num * subgenome * feature_type`, element-level bootstrap (n=10000); reports β=−0.322 (stage), β=+0.110 (stage×sub), β=−0.083 (3-way), 95% CI, bootstrap p | **Already coded** in [Figure4f_glm_joint.R](Figure4f_glm_joint.R) | `scripts/stats/figure_4f_binomial_glm.R` (port of `Figure4f_glm_joint.R`, reading real totals from `results/tables/figure_4f_homeologous_totals.tsv` instead of the hardcoded demo data currently in the file) |
| Results §Fig 5b, L540–542 | χ² test on 2×4 contingency table (subgenome × conservation category). Reports χ² = 296.8, df = 3, p < 2.2e-16 | **Not yet coded** | `scripts/stats/figure_5b_chisquared.R` |
| Results §Fig 5b, L542 | Cramér's V = 0.034 | Not yet coded | same script as above |
| Results §Fig 5b, L544–551 | Per-category two-proportion tests (z-test / `prop.test`) — "Orthologous and homeologous" +2.2 pp A>B, "Orthologous PADREs" +1.8 pp B>A, "Orthologous regions" +1.1 pp B>A | Not yet coded | `scripts/stats/figure_5b_proportion_tests.R` |

Two notes on the Fig 4f GLM port:

- The current [Figure4f_glm_joint.R](Figure4f_glm_joint.R) uses **hardcoded illustrative totals** (the `enh`/`tss` data frames at the top). When porting, replace those with the actual per-stage totals computed by `figure_4.R` (written to `results/tables/figure_4f_homeologous_totals.tsv`, the same numbers currently in [Figure4f_homeologous_PADREs_regions.tsv](Figure4f_homeologous_PADREs_regions.tsv)). This is the single most important refactor in the stats tree — the paper's β and p-values need to be regenerated from the real counts, not the demo values. Reproducing the same coefficients (β ≈ −0.322, +0.110, −0.083) is the pass/fail criterion for the port.
- [Figure4f_glm_bootstrap.R](Figure4f_glm_bootstrap.R) and [Figure4f_glm_test.R](Figure4f_glm_test.R) are superseded by the joint model; drop them.

---

## BED → bigBed conversion recommendations

BigBed = good swap when the file is used only for coordinate-based interval operations or as a visualisation track; bad swap when per-row metadata drives downstream logic (you'd just convert back to a data frame). Hosting `.bb` on data.genereg.net also gives range-request fetches over HTTP so users don't download the whole file.

| File | Recommendation | Rationale |
|---|---|---|
| `aPeaksToB.bed`, `bPeaksToA.bed` (Fig 4c) | **Convert → `.bb` (bed6) during upload** | Coord-only; used only for `import()` → GRanges overlaps and `ScoreMatrixBin`. |
| `aPeaksToZf.bed`, `bPeaksToZf.bed` (Fig 5c) | **Convert → `.bb` (bed6) during upload** | Same — coord-only. |
| `prim5_cPADREs.bed`, `Hpf12_cPADREs.bed` (Fig 5d tracks) | **Host a `.bb` alongside** (optional) | Browser viewing only; bb allows range queries. |
| ChromHMM `*_dense.bed` (Fig 3, 4, SupFig 3) | **Already converted** | `bbi/ChromHMM/CRHMM/S{stage}_CRHMMdense.bb` on the hub — use as-is. |
| PADRE per-stage BEDs | **Already converted** | `bbi/ChromHMM/PADREs/S{stage}_PADREs.bb` on the hub — use as-is. |
| `all_projections.bed` (190k rows, counts pipeline) | **Convert → `.bb` (bed6) during upload** | Coord-only; keep `.saf` alongside for `featureCounts`. |
| `PADRES_a.bed`, `PADRES_b.bed`, `PADRES_zf.bed` | **Drop** | No longer produced (Gviz step removed). |

Rule applied: if downstream logic is anything more than `import()` → GRanges ops → plot, keep BED/TSV; otherwise convert.

---

## Target repository layout

```
.
├── CLAUDE.md                            # already present
├── README.md                            # rewrite
├── .gitignore                           # new (data/_cache/, results/, .Rhistory, .RData)
├── manuscript/                          # already present, read-only
├── params/
│   └── params.yaml                      # single source of truth for inputs + params
├── scripts/
│   ├── _helpers.R                       # resolve_input(), subgenome lookup, theme, palettes
│   ├── figure_3.R                       # from FiguresTablesAlba/Figure3_v2.r
│   ├── figure_4.R                       # from FiguresTablesAlba/Figure4_v3.r + 4f helpers
│   ├── figure_5.R                       # from FiguresTablesAlba/Figure5_v2.r (panels 5b, 5c only; 5d → coords TSV)
│   ├── sup_figure_3.R                   # from FiguresTablesAlba/SupFig3.r (browser panels → coords TSV)
│   ├── sup_figure_4.R                   # from FiguresTablesAlba/SupFig4_v2.r
│   └── stats/
│       ├── figure_2_lrt_stages.R        # LRT for DE across stages (Results §Fig 2)
│       ├── figure_4f_binomial_glm.R     # port of Figure4f_glm_joint.R, reads real totals
│       ├── figure_5b_chisquared.R       # χ² + Cramér's V on 2×4 contingency
│       └── figure_5b_proportion_tests.R # per-category two-proportion z-tests
├── preprocessing/
│   ├── counts_calculation.R             # from countsCalculation/stepsCountCalculation_v2.r + the shell steps folded in
│   ├── edgeR_enhancers.R                # from DE/edgeR_enh_v3.r (produces mirror_data_enh.rds, res_all_enh.RData)
│   ├── edgeR_promoters.R                # from DE/edgeR_tss_v3.r (produces mirror_data_tss.rds, res_all_tss.RData)
│   ├── projections_carp_to_carp.R       # from Projections/CarpProjections_v3.r
│   ├── projections_carp_to_zf.R         # from Projections/carpToZfProj_v2.r + Carp2ZfProjectionsEveryStage.r
│   ├── homologous_coords.R              # from FiguresTablesAlba/homologousCoordinates.r
│   └── orthologous_coords.R             # from FiguresTablesAlba/orthologousCoordinates.r
├── results/
│   ├── figures/                         # PDF/PNG outputs: figure_<N>_*.pdf, sup_figure_<N>_*.pdf
│   └── tables/                          # summary TSVs, JSD matrices, browser coord files
├── data/
│   └── _cache/                          # gitignored; populated by resolve_input()
└── renv.lock
```

Design choices:
- Every input in `params.yaml` is a URL by default (`http://data.genereg.net/damir/CarpDevMaps/<file>` or existing public URLs). `resolve_input()` downloads on first use to `data/_cache/`. A user who prefers fully-offline work rewrites each string to a relative local path — no script changes required.
- Each figure script independent: `source('scripts/_helpers.R')`, `yaml::read_yaml('params/params.yaml')`, `set.seed(params$random_seed)`, write only to `results/`, print `sessionInfo()` at end, runnable from repo root with `Rscript scripts/figure_3.R` — per [CLAUDE.md](CLAUDE.md) rules.
- **No Gviz.** Figure 5d and the SupFig3 browser panels become `results/tables/*_browser_coordinates.tsv` files listing locus, chromosome, start, end, gene, transcript, and recommended track URLs. The README tells readers to paste those into UCSC / IGV.
- Fig 4 panels 4b/4d/4e/4f and Fig 5b each have small cached summary TSVs already in the repo root — they're moved to `results/tables/` and a `use_cached_summary: true` flag in `params.yaml` short-circuits heavy recomputation, keeping the repo laptop-runnable even when the lab data mirror is unreachable.
- `preprocessing/` is documented but optional for default figure regeneration. Running `figure_*.R` alone pulls `mirror_data_*.rds`, `padres_classes.RData`, `GR_homology.rds` etc. directly from cache. Readers who want bit-for-bit auditability run `preprocessing/*.R` first to rebuild those RDS from the featureCounts and BAMs.

---

## Critical files to modify / create

**New files:**
- [params/params.yaml](params/params.yaml) — all input keys from the tables above, plus `params: {fdr_threshold: 0.05, lfc_threshold: 1, random_seed: 42, dev_stages: [Dome, Shield, Esomites, Msomites, Lsomites, PreHatch], subgenomes: [A, B], use_cached_summary: false}`
- [scripts/_helpers.R](scripts/_helpers.R) — `resolve_input()` (URL-vs-local dispatch, caches to `data/_cache/`), `load_subgenome_map()`, `stage_palette()`, `winsorize()`, shared ggplot theme, `load_chromhmm_beds()`
- [scripts/figure_3.R](scripts/figure_3.R), [scripts/figure_4.R](scripts/figure_4.R), [scripts/figure_5.R](scripts/figure_5.R), [scripts/sup_figure_3.R](scripts/sup_figure_3.R), [scripts/sup_figure_4.R](scripts/sup_figure_4.R)
- [preprocessing/counts_calculation.R](preprocessing/counts_calculation.R), [preprocessing/edgeR_enhancers.R](preprocessing/edgeR_enhancers.R), [preprocessing/edgeR_promoters.R](preprocessing/edgeR_promoters.R), [preprocessing/projections_carp_to_carp.R](preprocessing/projections_carp_to_carp.R), [preprocessing/projections_carp_to_zf.R](preprocessing/projections_carp_to_zf.R), [preprocessing/homologous_coords.R](preprocessing/homologous_coords.R), [preprocessing/orthologous_coords.R](preprocessing/orthologous_coords.R)
- [README.md](README.md), [.gitignore](.gitignore), `renv/` + [renv.lock](renv.lock)

**Source files refactored (content moved, originals left in place so the migration is reversible):**
- [FiguresTablesAlba/Figure3_v2.r](FiguresTablesAlba/Figure3_v2.r) → scripts/figure_3.R
- [FiguresTablesAlba/Figure4_v3.r](FiguresTablesAlba/Figure4_v3.r) + [Figure4f_plots.R](Figure4f_plots.R) → scripts/figure_4.R
- [Figure4f_glm_joint.R](Figure4f_glm_joint.R) → scripts/stats/figure_4f_binomial_glm.R (rewire to read real totals)
- [FiguresTablesAlba/Figure5_v2.r](FiguresTablesAlba/Figure5_v2.r) → scripts/figure_5.R (port lines 1–594 only; lines 595–819 are dead code referencing undefined `matrices_by_subgenome`/`l_peaks` from a missing `Fig5.RData` workspace; 5d browser panel → coords TSV instead of Gviz)
- [FiguresTablesAlba/SupFig3.r](FiguresTablesAlba/SupFig3.r) → scripts/sup_figure_3.R (browser panels → coords TSV)
- [FiguresTablesAlba/SupFig4_v2.r](FiguresTablesAlba/SupFig4_v2.r) → scripts/sup_figure_4.R
- [DE/edgeR_enh_v3.r](DE/edgeR_enh_v3.r) → preprocessing/edgeR_enhancers.R
- [DE/edgeR_tss_v3.r](DE/edgeR_tss_v3.r) → preprocessing/edgeR_promoters.R
- [Projections/CarpProjections_v3.r](Projections/CarpProjections_v3.r) → preprocessing/projections_carp_to_carp.R
- [Projections/carpToZfProj_v2.r](Projections/carpToZfProj_v2.r) + [Projections/Carp2ZfProjectionsEveryStage.r](Projections/Carp2ZfProjectionsEveryStage.r) → preprocessing/projections_carp_to_zf.R
- [FiguresTablesAlba/homologousCoordinates.r](FiguresTablesAlba/homologousCoordinates.r) → preprocessing/homologous_coords.R
- [FiguresTablesAlba/orthologousCoordinates.r](FiguresTablesAlba/orthologousCoordinates.r) → preprocessing/orthologous_coords.R
- [countsCalculation/stepsCountCalculation_v2.r](countsCalculation/stepsCountCalculation_v2.r) → preprocessing/counts_calculation.R (with the shell pipeline comments promoted to actual `system()` calls or a Snakefile, as the user prefers)

**Dropped (intentionally):**
- [FiguresTablesAlba/IGV_screenshotFig5_v3.r](FiguresTablesAlba/IGV_screenshotFig5_v3.r) — not ported; its output is replaced by the browser-coordinate TSV.
- Also drop the Gviz blocks at the end of [FiguresTablesAlba/Figure3_v2.r](FiguresTablesAlba/Figure3_v2.r) (SOX2 browser panel) and [FiguresTablesAlba/SupFig3.r](FiguresTablesAlba/SupFig3.r). Emit those coordinates instead.
- [Figure4f_glm_bootstrap.R](Figure4f_glm_bootstrap.R), [Figure4f_glm_test.R](Figure4f_glm_test.R) — exploratory; `Figure4f_glm_joint.R` is the version that appears in the paper; keep only that one, folded into scripts/figure_4.R.

---

## Actions (ordered)

1. **Scaffold** — create `params/`, `scripts/`, `preprocessing/`, `results/{figures,tables}/`, `data/_cache/`, `.gitignore`, initialise `renv`.
2. **Write [scripts/_helpers.R](scripts/_helpers.R)** with `resolve_input()` (dispatch on `^https?://|^ftp://`), cache path resolution via `here::here("data/_cache")`, shared palettes / theme / subgenome lookup.
3. **Write [params/params.yaml](params/params.yaml)** with every key from the tables above; use `http://data.genereg.net/damir/CarpDevMaps/...` placeholders for `[new URL]` items; keep existing public URLs for Ensembl + danio-code-dcc + `prim5_cPADREs.bed`.
4. **Port each figure script** — one at a time, in the order 3 → 4 → 5 → SupFig3 → SupFig4. For each: remove hardcoded paths, swap in `params$inputs`, redirect outputs to `results/figures/figure_<N>_*.pdf` and `results/tables/figure_<N>_*.{csv,tsv}`, replace Gviz blocks with `write_tsv(browser_coords_df, ...)`, set seed, print `sessionInfo()`.
5. **Port each preprocessing script** — same treatment. Make them consume and write only via `resolve_input()` / `results/` (or `data/_cache/` for regenerated RDS intended for figure scripts).
5b. **Port / write the stats scripts** — port `Figure4f_glm_joint.R` to `scripts/stats/figure_4f_binomial_glm.R` reading real totals from `results/tables/figure_4f_homeologous_totals.tsv`; write `scripts/stats/figure_5b_chisquared.R` (chisq.test + Cramér's V) and `scripts/stats/figure_5b_proportion_tests.R` (per-category `prop.test`) consuming `results/tables/figure_5b_bar_chart.tsv`; write `scripts/stats/figure_2_lrt_stages.R` that runs the LRT on the full gene-level featureCounts. Each script prints a human-readable summary and writes a machine-readable TSV (`results/tables/stats_<script-name>.tsv`) with coefficient / statistic / df / p-value / CI columns.
6. **Drop-in verification against lab paths** — first pass, before swapping URLs: run each new script with `params.yaml` pointing at the existing lab-server paths (via ssh mount or local copies), compare output PDFs/tables against the current `manuscript/*.pptx` panels and the cached summary TSVs. Fix any regression.
7. **Convert the remaining BED files to `.bb`** — ChromHMM dense and per-stage PADRE beds are **already** `.bb` on the hub; skip. Only the four projection BEDs (`aPeaksToB`, `bPeaksToA`, `aPeaksToZf`, `bPeaksToZf`) and `all_projections.bed` still need `bedToBigBed`.
8. **Upload data depot** to `http://data.genereg.net/damir/CarpDevMaps/` — only the `[new URL]` subset (emissions, featureCounts TSVs, xlsx, RData/RDS caches, projection `.bb`, a/b_all_fields TSVs). Everything else already resolves to the track hub or existing public URLs; `params.yaml` just points at them. Verify a cold-clone can pull everything.
9. **Populate [renv.lock](renv.lock)** — `renv::snapshot()` after confirming every figure + preprocessing script runs on a fresh R session.
10. **Write [README.md](README.md)** — one-paragraph summary + citation; setup (`renv::restore()` → optional download + local edit of `params.yaml` → `Rscript scripts/figure_3.R`); figures table mapping figure → script → expected outputs → approximate runtime; download table mapping each `params.yaml` key to its URL; note on Figure 5d / SupFig3 browser coords (how to load into UCSC / IGV); contact / issue tracker.
11. **Final clean-up commit** — move superseded source scripts to an `archive/` folder (or leave them under their original paths, per `CLAUDE.md` read-only convention for `manuscript/`). Confirm the repo works from a clean clone.

---

## Verification

- **Figure-by-figure** visual diff: each `results/figures/figure_<N>_*.pdf` vs corresponding panels in `manuscript/New Figure3_v9.pptx`, `manuscript/Figure4_v10.pptx`, `manuscript/Figure5_v4.pptx`.
- **Numerical diff** of summary tables:
  - `results/tables/figure_4_jsd_divergence.tsv` vs [Figure4e_JSD_divergence.tsv](Figure4e_JSD_divergence.tsv) — exact match.
  - `results/tables/figure_4_jsd_heatmap.tsv` vs [Figure4d_JSD_heatmap.tsv](Figure4d_JSD_heatmap.tsv) — exact match.
  - `results/tables/figure_4_homeologous_totals.tsv` vs [Figure4f_homeologous_PADREs_regions.tsv](Figure4f_homeologous_PADREs_regions.tsv) — exact match.
  - `results/tables/figure_4b_totals.tsv` vs [Figure4b_totals.tsv](Figure4b_totals.tsv) — exact match.
  - `results/tables/figure_5b_bar_chart.tsv` vs [Figure5_bar_chart.tsv](Figure5_bar_chart.tsv) — exact match.
- **Statistical-test reproduction** — the numbers that appear literally in the Results section must come out of `scripts/stats/*.R`:
  - `figure_4f_binomial_glm.R` → β ≈ −0.322 (stage), β ≈ +0.110 (stage × subgenome), β ≈ −0.083 (three-way interaction), all bootstrap p < 0.0001 (10k reps, seed 42).
  - `figure_5b_chisquared.R` → χ² ≈ 296.8, df = 3, p < 2.2e-16, Cramér's V ≈ 0.034 (using the totals in [Figure5_bar_chart.tsv](Figure5_bar_chart.tsv)).
  - `figure_5b_proportion_tests.R` → "Orthologous and homeologous" +2.2 pp (A > B, p < 2.2e-16); "Orthologous PADREs" +1.8 pp (B > A, p < 2.2e-16); "Orthologous regions" +1.1 pp (B > A, p ≈ 5.0e-11).
- **Cache-fallback path**: set `use_cached_summary: true` in params.yaml on an air-gapped machine, rerun figure_4.R / figure_5.R, confirm panels reproduce from the cached TSVs alone.
- **Clean-clone test**: `git clone <repo> && cd <repo> && Rscript -e 'renv::restore()' && for f in scripts/*.R; do Rscript "$f"; done` — must complete without path errors.
- **Browser-coord sanity**: load `results/tables/figure_5d_browser_coordinates.tsv` locus in UCSC / IGV with the carp + zf tracks listed in the README; confirm the SOX2 region renders the way `manuscript/Figure5_v4.pptx` shows it.
