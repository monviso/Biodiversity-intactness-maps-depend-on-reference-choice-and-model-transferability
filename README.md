# Biodiversity intactness maps depend on reference choice and model transferability

This repository contains the code for evaluating how reference-site definitions affect the Biodiversity Intactness Index (BII) and how well models transfer to new studies and biomes.

- [Local R workflow](local-r/README.md): reference-site selection, response &#x20; calculations, and sensitivity analyses. Can run locally.

- [Modelling workflow](models/README.md): harmonized 500-m predictors, LMM and &#x20; CNN validation, and wall-to-wall mapping. The modelling analysis was originally run on &#x20; Monsoon HPC **https://in.nau.edu/arc/**.


## Data availability

The two input CSVs, data dictionary, and selected annual maps are available on Figshare: **https://doi.org/10.6084/m9.figshare.35271157**.
The released maps on Figshare cover the Amazon and Congo basins from 2001 to 2020; specifically, reports CNN with all predictors for the PREDICTS and
`HHLU\_3km\_90pct\_fwd0` reference definition. See the modelling workflow for instructions on obtaining the source rasters and generating other maps.

