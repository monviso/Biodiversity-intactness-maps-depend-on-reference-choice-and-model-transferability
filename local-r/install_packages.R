cran_packages <- c(
  "betapart", "broom.mixed", "data.table", "dplyr", "exactextractr",
  "future", "future.apply", "ggplot2", "lme4", "lmerTest", "patchwork",
  "performance", "purrr", "readr", "scales", "sf", "terra", "tibble",
  "tidyr"
)

missing <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)

if (!requireNamespace("predictsr", quietly = TRUE)) {
  message("Package `predictsr` is not installed. Install it from its official source ",
          "or provide BII_PREDICTS_CACHE before running Step 01.")
}
