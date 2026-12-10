# Recommended Figshare deposit

Use open, non-proprietary formats where possible (`.parquet` for typed tables,
`.csv` for small dictionaries). Include the Figshare DOI in the repository
README after publication.

## Minimum deposit for model reproduction

### `site_predictors.csv`

One row per sampled site, retaining the site/study identifiers, coordinates,
observation year, biome/taxonomy fields and any columns expected by the
preparation script.

### `bii_PRIMARY_reference_pools_raw.csv`

Long response table with one row per site × reference target. Minimum fields:

- identifiers: `site_id`, `study_id`, `target_id`, `response`;
- location/time: `longitude`, `latitude`, `observation_year`;
- strata: `biome`, `Kingdom` (and other reported taxonomic fields);
- outcomes: `RA_raw`, `Cs_unweighted_raw` as applicable;
- quality/validity indicators needed to reproduce exclusions.

The exact fields, units and identifiers must be documented in
`data_dictionary.csv`.

The following are regenerated and should not be deposited as required inputs:
`cnn_tensors.h5`, `lmm_site_predictors.parquet`, the split manifest, selected
configurations, fitted models, predictions, metrics and summary tables.

## Upstream RA/Cs reconstruction

Steps 01–04 regenerate reference membership, target values, rescaled abundance
and pairwise similarity. Do not deposit those intermediate outputs when the
goal is a complete rerun. Instead provide an authorised PREDICTS retrieval
route and instructions for downloading the required HHLU layers.

Confirm that redistribution is permitted by the PREDICTS data terms. If raw
records cannot be redistributed, provide scripts and identifiers that retrieve
them from the authorised source and deposit only derived tables that may be
shared.

## Predictor rasters

Do not upload full predictor rasters to GitHub or Figshare when source-provider
downloads can be documented. Model preparation users must download HHLU, HII,
WorldPop and GLCLU/GLAD. Wall-to-wall mapping additionally requires AOI
boundaries. Record versions, years, URLs, checksums, licences, resampling
methods and NoData rules.
