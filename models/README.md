# BII modelling and annual mapping

The original runs used NAU Monsoon. These R and Python entry points do not
require Slurm. Run on Linux or Windows Subsystem for Linux (WSL); use a GPU
where practical for the CNN. The mapping code uses POSIX file locking.

## Setup

Run all commands below from this `models/` directory. Install Python (3.11
is a suggested starting point), PyTorch for your CPU or GPU, and the Python
packages in `requirements.txt`. Install R packages `data.table`, `yaml`,
`lme4`, `lmerTest`, `performance`, `broom.mixed`, and `arrow`. Ensure the
GDAL commands `gdalbuildvrt` and `gdaladdo` are on PATH. The archive did
not include a lockfile for the original software environment.

Download `site_predictors.csv` and `bii_PRIMARY_reference_pools_raw.csv` from
the study's Figshare record into `data/`. See the repository-level README
for the DOI. Download the source HHLU fractions, HII, GLCLU and WorldPop
density rasters. Copy each `config.example.yml` to `config.yml` in the same
directory, then edit the input paths. Both configs must use the same work
directory. Use the study-country WorldPop density inputs for validation as
configured in the archived run, and the wall-to-wall tiled density rasters
for mapping. Do not substitute the study-country subset for mapping.

## Reproduce the validation

Run these in order. Use `cuda` instead of `cpu` if appropriate.

```bash
set -e
v=BII_corrected_validation
python "$v/01_prepare_predictors.py" --config "$v/config.yml" --workers 2
python "$v/02_make_validation_design.py" --config "$v/config.yml"
Rscript "$v/03_run_lmm_corrected.R" "$v/config.yml"
python "$v/04_run_cnn_corrected.py" --config "$v/config.yml" --device cpu
python "$v/05_make_summary.py" --config "$v/config.yml"
Rscript "$v/extract_selected_lmm_coefficients.R" "$v/config.yml"
```

Preparation, tensors, splits, training artifacts and summaries are generated
under `work/`. Use a fresh work directory if the inputs change.

## Generate additional maps

After validation, configure the Amazon and Congo boundary files in the
mapping config. For a first run, try one basin and one year:

```bash
set -e
m=BII_corrected_annual_mapping
Rscript "$m/01_refit_selected_lmm.R" "$m/config.yml"
python "$m/02_refit_selected_cnn.py" --config "$m/config.yml" --device cpu
b=(--config "$m/config.yml" --aoi congo --architecture CNN --year 2020)
python "$m/03_map_shard.py" "${b[@]}" --device cpu
python "$m/04_mosaic.py" "${b[@]}"
python "$m/05_derive_bii.py" "${b[@]}"
python "$m/06_audit_integrity.py" "${b[@]}"
# Optional: remove this run's tiles after reviewing the audit.
# python "$m/06_cleanup_tiles.py" "${b[@]}"
```

For LMM maps set `--architecture LMM`. Repeat the per-map commands for other
basins and years; the workflow produces selected and all-predictor maps,
including RA, Cs and derived BII. Keep the two regional Figshare map archives
outside Git. On a cluster, submit the same commands using your site's scheduler.
