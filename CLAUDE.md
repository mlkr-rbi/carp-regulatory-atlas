# CLAUDE.md

This file provides guidance to Claude (and Claude Code) when working with this repository.

## Project overview

This repository contains the code and metadata required to reproduce every figure in the manuscript **Mapping of the non-coding functional elements in allotetraploid Cyprinus carpio embryo development reveals subgenome variation of transcription regulation**. The compiled manuscript PDF and the final published figures are included under `manuscript/` for reference. All analyses are driven from a single parameter file so that reviewers and readers can re-run any figure from scratch.

## Repository layout

```
.
├── CLAUDE.md                 # This file — guidance for Claude
├── README.md                 # User-facing setup and run instructions
├── manuscript/
│   ├── manuscript.pdf        # Final PDF of the paper
│   └── figures/              # Final published figures (for visual comparison)
├── params/
│   └── params.yaml           # All input file locations + analysis parameters
├── scripts/
│   ├── _helpers.R            # Shared helpers (e.g. path resolver, theme)
│   ├── figure_1.R            # One script per figure
│   ├── figure_2.R
│   ├── figure_3.R
│   └── ...
├── results/
│   ├── figures/              # Generated plots (PDF preferred, PNG/SVG as needed)
│   └── tables/               # Intermediate calculations, stats, supplementary tables
├── data/                     # Optional local cache of input files (gitignored)
└── renv.lock                 # Pinned R package versions (or environment.yml for Python)
```

## Input data handling (online ↔ local)

All input file locations live in `params/params.yaml`. **Scripts must never hardcode paths.** Every input entry is a single string that is either a URL or a local path relative to the repo root. A helper in `scripts/_helpers.R` dispatches on the form of the string.

Example `params.yaml`:

```yaml
# Inputs ---------------------------------------------------------------
# Each entry may be either:
#   - a URL (default; data fetched on demand), or
#   - a local relative path (e.g. "data/counts.tsv") if the file has
#     been downloaded locally. See README for download links.

inputs:
  cage_counts:    "https://example.org/caveage/cage_counts.tsv"
  deseq_results:  "https://example.org/caveage/deseq2_500cell.rds"
  annotation_gtf: "https://example.org/caveage/astmex3.gtf.gz"
  sample_sheet:   "https://example.org/caveage/samples.csv"

# Parameters -----------------------------------------------------------
params:
  fdr_threshold:   0.05
  lfc_threshold:   1
  random_seed:     42
  dev_stages:      ["256cell", "500cell", "1kcell", "dome", "50pc-epiboly"]
```

Expected behaviour of the path resolver (`resolve_input()` in `_helpers.R`):

- If the string starts with `http://`, `https://`, or `ftp://`, download to a cache (e.g. `data/_cache/`) on first use and read from there on subsequent runs.
- Otherwise, treat the string as a path relative to the repo root and read directly.
- Users who prefer fully-offline work download the files once, place them under `data/`, and edit `params.yaml` so the strings point to those local paths. **No script changes are needed.**

## Script conventions

Each figure has its own standalone script in `scripts/`, named `figure_<N>.R` (use `figure_<N><letter>.R` only if a single panel demands its own heavy analysis). Every script must:

1. `source("scripts/_helpers.R")` at the top.
2. Load `params/params.yaml` via `yaml::read_yaml()`.
3. Resolve every input through `resolve_input()` — never read raw strings.
4. Set the random seed from `params$random_seed` if anything stochastic is used.
5. Write plots to `results/figures/figure_<N>.pdf` (and/or `.png`).
6. Write any intermediate tables (stats, gene lists, counts) to `results/tables/figure_<N>_<description>.csv` or `.tsv`.
7. Print `sessionInfo()` at the end so the exact environment is recorded in logs.
8. Be runnable from the repo root with no arguments:
   ```sh
   Rscript scripts/figure_1.R
   ```
9. Be independent of other figure scripts — no script may depend on another figure script's outputs. Shared preprocessing goes in `_helpers.R`.

## Outputs

- `results/figures/` — one or more files per figure script. PDF is preferred for vector panels; PNG or SVG acceptable where appropriate.
- `results/tables/` — CSV/TSV/RDS of any numbers cited in the paper text, statistical test outputs, gene lists, GO terms, etc.
- Nothing outside `results/` should be modified by a script.

## Dependencies

- **R** version and package versions are pinned in `renv.lock`. Restore with:
  ```r
  renv::restore()
  ```
- Core packages expected (list fully in README): `CAGEr`, `DESeq2`, `ChIPseeker`, `GenomicFeatures`, `txdbmaker`, `AnnotationHub`, `ggplot2`, `yaml`, `here`, `tidyverse`.
- Bioconductor is required; `renv` handles this if properly initialised.
- The README must include the minimal R version tested.

## When adding a new figure

1. Create `scripts/figure_<N>.R` following the conventions above.
2. Add any new inputs to `params/params.yaml` under a descriptive key.
3. Write outputs only to `results/figures/` and `results/tables/`, prefixed `figure_<N>_`.
4. Update the figures table in `README.md` with a one-line description, expected runtime, and any non-default memory/CPU needs.
5. If new packages are needed, install them, then update `renv.lock` with `renv::snapshot()`.

## When editing an existing figure

- Preserve the `figure_<N>` filename and output naming so existing references in the manuscript still resolve.
- If a panel's underlying analysis changes materially, note it in a short changelog at the top of the script.
- Re-run the script end-to-end before committing — do not commit partial output files.

## README requirements

The repo-level `README.md` (separate from this file) must contain:

- A one-paragraph project summary and citation.
- Download links for each input file listed in `params.yaml`, so offline users know where to get them.
- Step-by-step setup: clone → `renv::restore()` → optionally download inputs → edit `params.yaml` if using local files.
- A "Figures" table mapping each figure number to its script, expected outputs, and approximate runtime.
- The full package list with versions, or a pointer to `renv.lock`.
- Contact / issue-tracker info.

## Reproducibility expectations

- Scripts runnable in any order; no inter-figure dependencies.
- All paths relative to the repo root (prefer the `here` package).
- Random seeds set from `params.yaml` so runs are deterministic.
- `results/` should be regeneratable from a clean clone in one pass: `for f in scripts/figure_*.R; do Rscript "$f"; done`.
- Large intermediate files (e.g. downloaded references) belong in `data/_cache/` and must be gitignored.

## Things Claude should not do in this repo

- Do not hardcode file paths in scripts.
- Do not write outputs outside `results/`.
- Do not modify `manuscript/` — that folder is a read-only record of the submitted version.
- Do not introduce inter-script dependencies; move shared logic to `_helpers.R` instead.
- Do not silently update package versions; any dependency change must be reflected in `renv.lock` and noted in the commit message.