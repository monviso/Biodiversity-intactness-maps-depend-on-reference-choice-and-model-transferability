# ======================================================================
# BII HHLU GLOBAL-FOREST PIPELINE — CONFIGURATION
# ======================================================================
# Design:
#   * PREDICTS LULC/use intensity remain fixed site descriptors.
#   * HHLU changes REFERENCE ELIGIBILITY only.
#   * Raw RA is computed once and never changes among Primary-Minimal targets.
#   * Raw unweighted Cs is recomputed for each reference target.
#   * Raw BII = RA * Cs.
#   * No target normalization is used for model fitting.
#   * Main geography experiment:
#       ALL retained biomes
#       ALL_MINUS_ONE biome
#       ONLY_ONE biome
#   * Main taxonomy experiment:
#       ALL kingdoms
#       ALL_MINUS_ONE kingdom
#       ONLY_ONE kingdom
#   * No biome x kingdom crossing in the primary sensitivity analysis.
# ======================================================================

PROJECT_ROOT <- normalizePath(
  Sys.getenv("BII_PROJECT_ROOT", unset = "."),
  winslash = "/", mustWork = FALSE
)

env_path <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (nzchar(value)) normalizePath(value, winslash = "/", mustWork = FALSE) else default
}

# All generated products are written below this directory. Override with the
# BII_ANALYSIS_ROOT environment variable when desired.
HEAD_DIR <- env_path("BII_ANALYSIS_ROOT", file.path(PROJECT_ROOT, "outputs"))

# Source products
ECOREGIONS_FILE <- env_path(
  "BII_ECOREGIONS_FILE",
  file.path(PROJECT_ROOT, "external_data", "ecoregions", "Ecoregions2017.shp")
)

# Categorical HHLU used for Primary-Minimal eligibility.
HHLU_CLASS_ROOT <- env_path(
  "BII_HHLU_CLASS_ROOT",
  file.path(PROJECT_ROOT, "external_data", "HHLU", "High_Resolution_Harmonized_Land_Use")
)

# Continuous HHLU land-use fractions used as model predictors.
# Expected subfolders include agro, crop, past, prim, secd, urbn.
HHLU_FRACTION_ROOT <- env_path(
  "BII_HHLU_FRACTION_ROOT",
  file.path(PROJECT_ROOT, "external_data", "HHLU", "Landuse_Fraction")
)

# GLAD/GLCLU rasters.
GLAD_ROOT <- env_path(
  "BII_GLCLU_ROOT",
  file.path(PROJECT_ROOT, "external_data", "GLCLU")
)

# Human Influence Index annual rasters (used only by the legacy HII extractor).
HII_ROOT <- env_path(
  "BII_HII_ROOT",
  file.path(PROJECT_ROOT, "external_data", "HII")
)

# WorldPop annual folders.
WORLDPOP_ROOT <- env_path(
  "BII_WORLDPOP_ROOT",
  file.path(PROJECT_ROOT, "external_data", "WorldPop", "raster")
)

# Optional PREDICTS local cache. Pipeline normally uses predictsr.
PREDICTS_CACHE <- env_path(
  "BII_PREDICTS_CACHE",
  file.path(PROJECT_ROOT, "data", "raw", "predicts_full.rds")
)

# Remote-sensing period
FIRST_RS_YEAR <- 2000L
LAST_RS_YEAR <- 2020L

# HHLU Primary-like classes used for the reference-state experiment.
# Keep class 1 and 2 separate in the biome-domain diagnostic, but combined
# for eligibility unless the diagnostic motivates a later change.
HHLU_PRIMARY_CLASSES <- c(1L, 2L)

# Six HHLU eligibility definitions:
#   0 km x fwd0
#   0 km x fwd2
#   3 km, 50% x fwd0
#   3 km, 50% x fwd2
#   3 km, 90% x fwd0
#   3 km, 90% x fwd2
BUFFER_RADIUS_M <- 3000
BUFFER_THRESHOLDS <- c(0.50, 0.90)
FORWARD_YEARS <- c(0L, 2L)

# Historical focal rule retained from the previous analysis:
# class 1/2 at every available year 2000 -> observation year.
REQUIRE_COMPLETE_HISTORICAL_WINDOW <- TRUE
REQUIRE_COMPLETE_FORWARD_WINDOW <- TRUE

# ----------------------------------------------------------------------
# BIOME DOMAIN
# ----------------------------------------------------------------------
# 00b_HHLU_biome_domain_test.R evaluates all of these before Step 01.
ALL_PRESENT_BIOMES <- c(
  "Tropical & Subtropical Moist Broadleaf Forests",
  "Temperate Broadleaf & Mixed Forests",
  "Mediterranean Forests, Woodlands & Scrub",
  "Tropical & Subtropical Grasslands, Savannas & Shrublands",
  "Temperate Conifer Forests",
  "Temperate Grasslands, Savannas & Shrublands",
  "Deserts & Xeric Shrublands",
  "Mangroves",
  "Tropical & Subtropical Dry Broadleaf Forests",
  "Montane Grasslands & Shrublands",
  "Tropical & Subtropical Coniferous Forests",
  "Boreal Forests/Taiga",
  "Flooded Grasslands & Savannas",
  "Tundra"
)

# IMPORTANT:
# Run 00b first, inspect HHLU class 1/2 support, then edit this vector.
# The provisional forest-oriented list below is deliberately explicit and
# should be confirmed against the diagnostic before running Step 01.
RETAINED_BIOMES <- ALL_PRESENT_BIOMES

# Equal point sample per biome for the pre-screen.
BIOME_TEST_YEAR <- 2020L
BIOME_TEST_N_POINTS <- 10000L
BIOME_TEST_SEED <- 42L

# ----------------------------------------------------------------------
# REFERENCE POOLS
# ----------------------------------------------------------------------
MIN_REFERENCE_SITES <- 1L

# 1 PREDICTS + 6 HHLU SCENARIO_ONLY + 6 HHLU INTERSECTION = 13 targets.
REFERENCE_POOL_TYPES <- c("SCENARIO_ONLY", "INTERSECTION")

# Primary modelling Cs track.
USE_UNWEIGHTED_CS <- TRUE

# ----------------------------------------------------------------------
# PREDICTOR EXTRACTION
# ----------------------------------------------------------------------
# HHLU fraction model uses primary as compositional reference.
HHLU_FRACTION_CLASSES <- c("agro", "crop", "past", "prim", "secd", "urbn")
HHLU_REFERENCE_FRACTION <- "prim"

# Search radius/support for local predictor extraction.
# HHLU fraction layers are already fraction products; extraction defaults
# to site value. Set >0 only if the stored product is not already buffered.
HHLU_FRACTION_EXTRACTION_BUFFER_M <- 0

# GLAD is treated categorically at the focal site in the coefficient model.
GLAD_EXTRACTION_BUFFER_M <- 0

# WorldPop: site-level annual raster value by default.
WORLDPOP_EXTRACTION_BUFFER_M <- 0

# WorldPop transform before model decomposition.
WORLDPOP_TRANSFORM <- "log1p"  # "log1p" | "none"

# ----------------------------------------------------------------------
# MIXED MODEL
# ----------------------------------------------------------------------
# Raw targets are not normalized. Link transforms are statistical only.
RA_TRANSFORM <- "log1p"
CS_TRANSFORM <- "logit"
CS_EPS <- 1e-6

# Study random intercept is mandatory.
MODEL_RANDOM_EFFECT <- "study_id"

# Predictor scaling:
# HHLU fractions and 0/1 GLAD indicators remain native.
# WorldPop is globally z-scaled AFTER optional log1p, using constants
# estimated once from the ALL retained-biome site table and reused in every
# biome/kingdom sensitivity fit.
SCALE_WORLDPOP <- TRUE

# Subset support thresholds.
# These control ONLY_ONE fits. ALL_MINUS_ONE fits are retained whenever the
# resulting dataset still satisfies the model-level minimum.
MIN_OBS_MODEL <- 100L
MIN_STUDIES_MODEL <- 10L
MIN_STUDIES_WITH_WITHIN_VARIATION <- 5L

# Grouped CV
CV_FOLDS <- 5L
CV_SEED <- 42L

# ----------------------------------------------------------------------
# OUTPUTS
# ----------------------------------------------------------------------
ANALYSIS_ROOT <- HEAD_DIR
DIRS <- list(
  prestep = file.path(ANALYSIS_ROOT, "00b_hhlu_biome_test"),
  step01 = file.path(ANALYSIS_ROOT, "01_reference_membership"),
  step02 = file.path(ANALYSIS_ROOT, "02_reference_sensitivity"),
  step03 = file.path(ANALYSIS_ROOT, "03_raw_bii"),
  step04 = file.path(ANALYSIS_ROOT, "04_reference_targets"),
  step05 = file.path(ANALYSIS_ROOT, "05_predictors"),
  step06 = file.path(ANALYSIS_ROOT, "06_support"),
  step07 = file.path(ANALYSIS_ROOT, "07_models"),
  step08 = file.path(ANALYSIS_ROOT, "08_biome_sensitivity"),
  step09 = file.path(ANALYSIS_ROOT, "09_kingdom_sensitivity"),
  step10 = file.path(ANALYSIS_ROOT, "10_figures"),
  cache = file.path(ANALYSIS_ROOT, "cache")
)

invisible(lapply(DIRS, dir.create, recursive = TRUE, showWarnings = FALSE))

PLOT_DPI <- 320
OVERWRITE_EXTRACTIONS <- FALSE
OVERWRITE_MODELS <- FALSE
