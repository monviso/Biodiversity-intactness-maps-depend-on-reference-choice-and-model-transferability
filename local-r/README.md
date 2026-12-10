# BII reference-definition sensitivity: local R workflow

This repository contains the local R workflow used to construct alternative
primary/minimal reference pools, calculate relative abundance (RA),
compositional similarity (Cs) and raw BII, audit reference support, and run the
original mixed-model sensitivity analyses.

The scientific calculations are unchanged from the supplied scripts. The only
repository-level changes are portable paths, a single environment-based
configuration, installation helpers, and documentation.

## What this repository covers

1. Diagnose HHLU class support across biomes.
2. Build PREDICTS and HHLU reference memberships.
3. Summarize reference-definition sensitivity.
4. Calculate RA once and scenario-specific Cs and BII.
5. Build reference-target tables.
6. Extract site-level raster predictors.
7. Audit support and within-study spatial separation.
8. Fit the original local LMM workflow and complete-study holdouts.
9. Evaluate biome and kingdom transfer.
10. Produce coefficient figures and paper tables.

The **final harmonized 500-m LMM/CNN validation and annual wall-to-wall
mapping workflow is a separate HPC repository**. Keeping it separate prevents
the historical local model code from being confused with the corrected final
model-selection design.

## Repository layout

```text
R/                    Analysis scripts, ordered by numeric prefix
config/               Example environment configuration
data/figshare/        Instructions for the analysis-ready Figshare deposit
external_data/        User-supplied rasters and boundaries (not versioned)
outputs/              Generated products (not versioned)
install_packages.R    Installs the required R packages
run_local_pipeline.R  Runs a selected range of ordered steps
```

## Software

Use R 4.2 or newer. Install dependencies from the repository root:

```r
source("install_packages.R")
```

The workflow uses `betapart`, `broom.mixed`, `data.table`, `dplyr`,
`exactextractr`, `future`, `future.apply`, `ggplot2`, `lme4`, `lmerTest`,
`patchwork`, `performance`, `predictsr`, `purrr`, `readr`, `scales`, `sf`,
`terra`, `tibble`, and `tidyr`.

## Configuration

Copy `config/.Renviron.example` to `.Renviron`, edit its paths, restart R, and
run from the repository root. No script requires a user-specific absolute path.

The most important settings are:

- `BII_ANALYSIS_ROOT`: generated outputs;
- `BII_PREDICTS_CACHE`: optional local PREDICTS RDS cache;
- `BII_ECOREGIONS_FILE`: RESOLVE ecoregion shapefile;
- `BII_HHLU_CLASS_ROOT`: annual categorical HHLU layers;
- `BII_HHLU_FRACTION_ROOT`: annual HHLU fractional layers;
- `BII_GLCLU_ROOT`: GLCLU/GLAD layers;
- `BII_WORLDPOP_ROOT`: annual WorldPop folders;
- `BII_HII_ROOT`: annual HII layers for the legacy HII extractor.

Scientific settings, including retained biomes and reference definitions, are
in `R/00_config.R` and must be reported if changed.

## Running the workflow

Run one script at a time while inspecting its audit outputs, or use the runner:

```bash
Rscript run_local_pipeline.R --from 01 --to 06
```

The pre-step `00b` is intentionally not automatic: inspect its biome-domain
output and confirm `RETAINED_BIOMES` in `R/00_config.R` before Step 01.

Recommended order:

| Order | Script | Purpose |
|---:|---|---|
| 0 | `R/00b_HHLU_biome_domain_test.R` | HHLU support diagnostic |
| 1 | `R/01_build_reference_membership.R` | Reference membership |
| 2 | `R/02_reference_sensitivity.R` | Reference turnover/support |
| 3 | `R/03_build_raw_RA_Cs_BII.R` | RA, Cs and BII components |
| 4 | `R/04_build_reference_targets.R` | Long target table |
| 5 | `R/05_extract_predictors.R` | Predictor extraction |
| 6 | `R/06_support_and_sampling_audit.R` | Support audit |
| 6a | `R/06a_within_study_spatial_audit.R` | Spatial separation audit |
| 7 | `R/07_fit_reference_models.R` | Original local LMM fits |
| 7b | `R/07b_repeated_complete_study_holdout.R` | Study holdouts |
| 8 | `R/08_biome_sensitivity.R` | Biome transfer |
| 9 | `R/09_kingdom_sensitivity.R` | Kingdom transfer |
| 10 | `R/10_coefficient_figures.R` | Figures |
| 11 | `R/11_paper_tables.R` | Tables |

`R/05_extract_predictors_HII_legacy.R` is retained for provenance but is not
part of the default sequence.

## Figshare analysis-ready data

The recommended Figshare deposit is a **long analysis-ready point table** with
one row per PREDICTS site and response/reference target, containing stable site
and study identifiers, coordinates, observation year, biome/taxonomy fields,
RA, scenario-specific Cs, target identifiers, and all model predictor values.
The two final tabular outputs needed by the modelling repository are
`site_predictors.csv` and `bii_PRIMARY_reference_pools_raw.csv`. The corrected
model-preparation code regenerates its harmonized 500-m LMM table and CNN
spatial tensors from these tables and the original predictor rasters. Therefore
the prepared tensors and harmonized tables are not part of the deposit.

It is **not sufficient to reconstruct reference membership, species-level RA
or Cs from raw observations** unless it also contains the necessary
taxon-by-site abundance records and reference-membership information. For full
upstream reproducibility, deposit the additional derived membership and target
tables described in `data/figshare/README.md`, subject to PREDICTS licensing.

## Wall-to-wall mapping

Users running model preparation must download the source predictor rasters from
their original providers (HHLU, HII, WorldPop, and GLCLU/GLAD), retain their
spatial metadata and NoData definitions, and configure their locations. This is
required even when only sampled-site fitting is reproduced, because CNN
contexts are extracted from the surrounding rasters. AOI boundaries are needed
only for wall-to-wall mapping.

## Reproducibility notes

- Keep study-level splits and random seeds under version control.
- Do not commit raw rasters, caches, model checkpoints, tiles, logs, or maps.
- Record source-product versions, download dates, checksums, and licences.
- The final corrected LMM/CNN workflow must select predictor configurations on
  development data only and evaluate the locked studies exactly once.
- Biome transferability must be recomputed using the final selected model and
  the same 500-m predictor representation used during training.

## Citation and licence

Add the manuscript citation, Figshare DOI, GitHub release DOI, and an explicit
software licence before public release. Data remain governed by the licences
of PREDICTS and each predictor product.
