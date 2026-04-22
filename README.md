# Carp developmental maps — reproducibility repository

Code and metadata to reproduce every figure, supplementary figure, and
statistical test in **Mapping of the non-coding functional elements in
allotetraploid *Cyprinus carpio* embryo development reveals subgenome variation
of transcription regulation**.

The compiled manuscript is under [manuscript/](manuscript/). All analyses are
driven from [params/params.yaml](params/params.yaml) so a reader can clone the
repository, restore the R environment with `renv::restore()`, and regenerate
any panel or reported statistic with a single `Rscript` invocation.

## Quick start

```sh
git clone <repo-url> Carp
cd Carp
Rscript -e 'renv::restore()'

# Optional: to work fully offline, pre-download the files listed in
# params/params.yaml into data/ and replace the URL strings with
# repo-relative paths. No script changes are needed.

Rscript scripts/figure_3.R
```

Every script in [scripts/](scripts/) and [preprocessing/](preprocessing/) is
independent: each sources [scripts/_helpers.R](scripts/_helpers.R), reads
[params/params.yaml](params/params.yaml), writes outputs under
[results/figures/](results/figures/) and [results/tables/](results/tables/),
and prints `sessionInfo()` at the end.

Minimum tested R version: **4.4.0**. Bioconductor is required;
[renv.lock](renv.lock) pins every package version.

## Figures

| Figure | Script | Outputs | Runtime |
|---|---|---|---|
| Figure 3 — chromatin state maps | [scripts/figure_3.R](scripts/figure_3.R) | `figure_3_*.pdf`, `figure_3_*.tsv`, `figure_3h_browser_coordinates.tsv` | ~12 min |
| Figure 4 — homeolog divergence | [scripts/figure_4.R](scripts/figure_4.R) | `figure_4_*.pdf`, `figure_4b_totals.tsv`, `figure_4_jsd_*.tsv`, `figure_4f_homeologous_totals.tsv` | ~8 min |
| Figure 5 — cross-species conservation | [scripts/figure_5.R](scripts/figure_5.R) | `figure_5_*.pdf`, `figure_5b_bar_chart.tsv`, `figure_5d_browser_coordinates.tsv` | ~6 min |
| Supplementary Figure 3 | [scripts/sup_figure_3.R](scripts/sup_figure_3.R) | `sup_figure_3_*.pdf`, `sup_figure_3_browser_coordinates.tsv` | ~10 min |
| Supplementary Figure 4 | [scripts/sup_figure_4.R](scripts/sup_figure_4.R) | `sup_figure_4_*.pdf` | ~4 min |

Figures 1 and 2 are schematic / summary panels and have no R script.

## Statistical tests reported in the manuscript

Every number cited in Results is produced by one of these scripts and written
to `results/tables/stats_*.tsv`:

| Manuscript passage | Script | Output |
|---|---|---|
| Results §Fig 2 — edgeR LRT across the six stages | [scripts/stats/figure_2_lrt_stages.R](scripts/stats/figure_2_lrt_stages.R) | `stats_figure_2_lrt_stages.tsv`, `stats_figure_2_lrt_topgenes.tsv` |
| Results §Fig 4f — joint binomial GLM with element-level bootstrap | [scripts/stats/figure_4f_binomial_glm.R](scripts/stats/figure_4f_binomial_glm.R) | `stats_figure_4f_binomial_glm.tsv` |
| Results §Fig 5b — χ² + Cramér's V on subgenome × category | [scripts/stats/figure_5b_chisquared.R](scripts/stats/figure_5b_chisquared.R) | `stats_figure_5b_chisquared.tsv` |
| Results §Fig 5b — per-category two-proportion tests | [scripts/stats/figure_5b_proportion_tests.R](scripts/stats/figure_5b_proportion_tests.R) | `stats_figure_5b_proportion_tests.tsv` |

Expected headline numbers:

- Figure 4f: β ≈ −0.322 (stage), β ≈ +0.110 (stage × subgenome), β ≈ −0.083
  (three-way interaction), all bootstrap p < 0.0001 at 10,000 iterations, seed 42.
- Figure 5b: χ² ≈ 296.8, df = 3, p < 2.2e-16, Cramér's V ≈ 0.034.
- Figure 5b per-category: "Orthologous and homeologous" +2.2 pp A > B;
  "Orthologous PADREs" +1.8 pp B > A; "Orthologous regions" +1.1 pp B > A.

## Preprocessing

Figure scripts consume cached RDS / RData objects served from the data depot
(see URL table below). To rebuild those objects from raw featureCounts /
liftOver output, run the preprocessing scripts. Each one is optional for
regenerating figures but required for bit-for-bit auditability.

| Script | Produces |
|---|---|
| [preprocessing/counts_calculation.R](preprocessing/counts_calculation.R) | `all_projections.bed`, `.saf`, and the `featureCounts` shell command for the projection-count matrix |
| [preprocessing/edgeR_enhancers.R](preprocessing/edgeR_enhancers.R) | `mirror_data_enh.rds`, `res_all_enh.RData` |
| [preprocessing/edgeR_promoters.R](preprocessing/edgeR_promoters.R) | `mirror_data_tss.rds`, `res_all_tss.RData` |
| [preprocessing/projections_carp_to_carp.R](preprocessing/projections_carp_to_carp.R) | `padres_classes.RData`, `df_proj.RData`, `GR_homology.rds`, `aPeaksToB.bed`, `bPeaksToA.bed`, `a_all_fields.tsv`, `b_all_fields.tsv` |
| [preprocessing/projections_carp_to_zf.R](preprocessing/projections_carp_to_zf.R) | `peaks_homology.rds`, `aPeaksToZf.bed`, `bPeaksToZf.bed` |
| [preprocessing/homologous_coords.R](preprocessing/homologous_coords.R) | `homeologous_coordinates_allStages.csv` |
| [preprocessing/orthologous_coords.R](preprocessing/orthologous_coords.R) | `orthologous_coordinates_allStages.csv` |

## Browser panels (Figure 3H, Figure 5d, SupFig 3)

Gviz browser panels are **not** rendered by R. The figure scripts instead emit
TSVs listing locus, chromosome, start, end, gene, and transcript:

- `results/tables/figure_3h_browser_coordinates.tsv`
- `results/tables/figure_5d_browser_coordinates.tsv`
- `results/tables/sup_figure_3_browser_coordinates.tsv`

Paste the coordinates into UCSC or IGV together with the recommended tracks
(the same URLs declared under `inputs:` in `params/params.yaml`). For the
zebrafish ortholog view in Figure 5d, use the ATAC / PADRE tracks listed under
`zf_atac_mid_bigwig` and `zf_prim5_cpadres_bed`.

## Input data locations

Files come from three hosts. All are set in [params/params.yaml](params/params.yaml)
and routed through `resolve_input()` in [scripts/_helpers.R](scripts/_helpers.R),
which caches downloads under `data/_cache/`.

- **[hub]** — UCSC track hub at `https://trackhub2.genereg.net/Carp_hub/GCA_905221575.1/`
  (ATAC / ChIP bigWigs, ChromHMM dense bigBeds, per-stage PADRE bigBeds,
  phastCons bigWig, CompGen MAFs).
- **[depot]** — `http://data.genereg.net/damir/CarpDevMaps/` (ChromHMM
  emission matrix, CAGE RDS, subgenome XLSX, featureCounts TSVs, preprocessing
  RDS/RData caches, projection BEDs, liftOver chains).
- **[public]** — Ensembl 113 GTF, danio-code-dcc ATAC, `data.genereg.net/damir/prim5_cPADREs.bed`.

For a full URL-by-URL listing, see `params/params.yaml`.

### Offline mode

Download the files once to a local directory of your choice, then replace each
URL in `params/params.yaml` with the repo-relative path. For example:

```yaml
inputs:
  cage_rds: "data/carpCAGEexp.rds"      # instead of the depot URL
```

`resolve_input()` detects the change automatically — no script edits required.

## Cached summary fallback

Four small TSVs (Figure 4b totals, 4d/4e JSD matrices, 4f homeolog totals,
5b bar chart) ship in-repo and are referenced as `cached_*` keys in
`params/params.yaml`. Setting

```yaml
params:
  use_cached_summary: true
```

skips the heavy recomputation in `figure_4.R` and `figure_5.R`, so the
repository remains runnable on a laptop without network access.

## Repository layout

```
.
├── CLAUDE.md                         # guidance for Claude / Claude Code
├── README.md                         # this file
├── manuscript/                       # read-only record of the submitted version
├── params/params.yaml                # single source of truth for inputs + params
├── scripts/
│   ├── _helpers.R                    # resolve_input(), shared palette, theme, utils
│   ├── figure_3.R, figure_4.R, figure_5.R
│   ├── sup_figure_3.R, sup_figure_4.R
│   └── stats/                        # runnable scripts for every reported statistic
├── preprocessing/                    # featureCounts → RDS / RData rebuilders
├── results/
│   ├── figures/                      # generated PDFs
│   └── tables/                       # generated TSVs / CSVs
├── data/_cache/                      # auto-populated by resolve_input() (gitignored)
└── renv.lock                         # pinned R package versions
```

## Contact

Questions and issues: please open an issue in this repository, or contact
<damir.baranasic@irb.hr>.
