#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
value_after <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}

from <- value_after("--from", "01")
to <- value_after("--to", "11")

steps <- c(
  "01" = "R/01_build_reference_membership.R",
  "02" = "R/02_reference_sensitivity.R",
  "03" = "R/03_build_raw_RA_Cs_BII.R",
  "04" = "R/04_build_reference_targets.R",
  "05" = "R/05_extract_predictors.R",
  "06" = "R/06_support_and_sampling_audit.R",
  "06a" = "R/06a_within_study_spatial_audit.R",
  "07" = "R/07_fit_reference_models.R",
  "07b" = "R/07b_repeated_complete_study_holdout.R",
  "08" = "R/08_biome_sensitivity.R",
  "09" = "R/09_kingdom_sensitivity.R",
  "10" = "R/10_coefficient_figures.R",
  "11" = "R/11_paper_tables.R"
)

if (!from %in% names(steps) || !to %in% names(steps)) {
  stop("Unknown step. Valid values: ", paste(names(steps), collapse = ", "))
}
selected <- steps[seq(match(from, names(steps)), match(to, names(steps)))]

for (script in selected) {
  message("\n===== RUNNING ", script, " =====")
  status <- system2(file.path(R.home("bin"), "Rscript"), script)
  if (!identical(status, 0L)) stop("Pipeline stopped at ", script)
}
