# ======================================================================
# STEP 01 — GLOBAL HHLU REFERENCE-MEMBERSHIP PIPELINE
# PREDICTS + SIX HHLU PRIMARY/MINIMAL REFERENCE DEFINITIONS
# ======================================================================
#
# SCIENTIFIC DESIGN
# -----------------
# PREDICTS land-use/use-intensity labels are NEVER overwritten.
#
# HHLU changes only whether a site is eligible to act as a
# Primary-Minimal REFERENCE.
#
# All focal biodiversity observations remain available downstream whenever
# their study contains a valid reference pool.
#
# Historical HHLU eligibility
# ---------------------------
# Candidate HHLU reference sites must:
#
#   1. have complete HHLU focal-pixel history from 2000 through the
#      observation year;
#
#   2. be HHLU class 1 or 2 in at least 50% of those historical years;
#
#   3. never spend >2 CONSECUTIVE historical years outside classes 1/2.
#
# This is intentionally noise-tolerant: isolated annual HHLU class changes
# do not automatically eliminate a site, while persistent conversion does.
#
# Six HHLU reference definitions
# ------------------------------
# After passing historical eligibility, sites are evaluated under:
#
#   HHLU_0km_NA_fwd0
#   HHLU_0km_NA_fwd2
#   HHLU_3km_50pct_fwd0
#   HHLU_3km_50pct_fwd2
#   HHLU_3km_90pct_fwd0
#   HHLU_3km_90pct_fwd2
#
# fwd0:
#   scenario rule evaluated at observation year only.
#
# fwd2:
#   scenario rule must remain satisfied at observation year, t+1 and t+2.
#
# 3-km scenarios:
#   focal pixel must remain class 1/2 AND the HHLU class-1/2 proportion
#   inside the 3-km buffer must remain >= threshold.
#
# OUTPUT
# ------
# <BII_ANALYSIS_ROOT>/01_reference_membership/
#   data/
#     00_dataset_flow.csv
#     site_base_table.csv
#     scenario_definitions.csv
#     reference_site_membership_long.csv
#     reference_site_membership_long.rds
#     reference_support_summary.csv
#     historical_eligibility_by_biome.csv
#     historical_eligibility_site_level.csv
#     historical_failure_reasons.csv
#     scenario_failure_reasons.csv
#
#   cache/
#     hhlu_site_year_YYYY.rds
#     hhlu_site_year_all.rds
#
# ======================================================================


# ----------------------------------------------------------------------
# 0. Configuration and helpers
# ----------------------------------------------------------------------

source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))


# ----------------------------------------------------------------------
# 1. Packages
# ----------------------------------------------------------------------

required <- c(
  "predictsr",
  "dplyr",
  "tidyr",
  "purrr",
  "readr",
  "tibble",
  "sf",
  "terra",
  "exactextractr"
)

missing <- required[
  !vapply(
    required,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing) > 0L) {
  stop(
    "Install missing packages first:\n",
    "install.packages(c(",
    paste(
      sprintf('"%s"', missing),
      collapse = ", "
    ),
    "))"
  )
}

suppressPackageStartupMessages({
  library(predictsr)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(tibble)
  library(sf)
  library(terra)
  library(exactextractr)
})

sf_use_s2(TRUE)


# ----------------------------------------------------------------------
# 2. Paths
# ----------------------------------------------------------------------

DATA_DIR <- file.path(
  DIRS$step01,
  "data"
)

CACHE_DIR <- file.path(
  DIRS$step01,
  "cache"
)

dir.create(
  DATA_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  CACHE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ----------------------------------------------------------------------
# 3. Historical eligibility settings
# ----------------------------------------------------------------------

HISTORY_MIN_PRIMARY_FRACTION <- 0.50

HISTORY_MAX_CONSECUTIVE_NONPRIMARY <- 3L


message(
  "Historical HHLU rule: >= ",
  HISTORY_MIN_PRIMARY_FRACTION * 100,
  "% class 1/2 from ",
  FIRST_RS_YEAR,
  " to observation year, with <= ",
  HISTORY_MAX_CONSECUTIVE_NONPRIMARY,
  " consecutive non-primary years."
)


# ----------------------------------------------------------------------
# 4. Utilities specific to this step
# ----------------------------------------------------------------------

max_consecutive_nonprimary <- function(
    primary_flag
) {
  
  # Input should already contain available historical years only.
  x <- as.logical(
    primary_flag
  )
  
  x <- x[
    !is.na(x)
  ]
  
  if (length(x) == 0L) {
    return(
      NA_integer_
    )
  }
  
  nonprimary <- !x
  
  rr <- rle(
    nonprimary
  )
  
  if (!any(rr$values)) {
    return(
      0L
    )
  }
  
  as.integer(
    max(
      rr$lengths[
        rr$values
      ]
    )
  )
}


summarise_selection_step <- function(
    data,
    step_name
) {
  
  tibble(
    step =
      step_name,
    
    n_rows =
      nrow(
        data
      ),
    
    n_sites =
      safe_n_distinct(
        data$site_id
      ),
    
    n_studies =
      safe_n_distinct(
        data$study_id
      ),
    
    n_predicts_primary =
      safe_n_distinct(
        data$site_id[
          data$predicts_primary %in% TRUE
        ]
      ),
    
    n_biomes =
      safe_n_distinct(
        data$biome
      ),
    
    n_kingdoms =
      safe_n_distinct(
        data$Kingdom
      )
  )
}


# ----------------------------------------------------------------------
# 5. Load full current PREDICTS
# ----------------------------------------------------------------------

if (
  file.exists(
    PREDICTS_CACHE
  )
) {
  
  message(
    "Loading cached full PREDICTS: ",
    PREDICTS_CACHE
  )
  
  pr_raw <- readRDS(
    PREDICTS_CACHE
  )
  
} else {
  
  message(
    "Loading full current PREDICTS via predictsr::GetPredictsData()"
  )
  
  pr_raw <- predictsr::GetPredictsData()
  
  dir.create(
    dirname(
      PREDICTS_CACHE
    ),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  saveRDS(
    pr_raw,
    PREDICTS_CACHE
  )
}


pr <- standardise_predicts(
  pr_raw
)


# ----------------------------------------------------------------------
# 6. Restrict to retained biomes + RS period
# ----------------------------------------------------------------------

if (
  !length(
    RETAINED_BIOMES
  )
) {
  stop(
    "RETAINED_BIOMES is empty in 00_config.R"
  )
}


flow <- list()

flow[[1]] <- summarise_selection_step(
  pr,
  "Full predictsr retrieval"
)


pr_domain <- pr |>
  filter(
    biome %in%
      RETAINED_BIOMES,
    
    !is.na(
      observation_year
    ),
    
    observation_year >=
      FIRST_RS_YEAR,
    
    observation_year <=
      LAST_RS_YEAR,
    
    is.finite(
      latitude
    ),
    
    is.finite(
      longitude
    ),
    
    !is.na(
      study_id
    ),
    
    !is.na(
      site_id
    )
  )


flow[[2]] <- summarise_selection_step(
  pr_domain,
  "Retained biomes + RS years + valid coordinates"
)


write_csv_safe(
  bind_rows(
    flow
  ),
  file.path(
    DATA_DIR,
    "00_dataset_flow.csv"
  )
)


write_csv_safe(
  pr_domain,
  file.path(
    DATA_DIR,
    "predicts_analysis_records.csv"
  )
)


# ----------------------------------------------------------------------
# 7. One row per biodiversity site
# ----------------------------------------------------------------------

site_data <- pr_domain |>
  group_by(
    site_id
  ) |>
  summarise(
    study_id =
      first_non_missing(
        study_id
      ),
    
    latitude =
      first_non_missing(
        latitude
      ),
    
    longitude =
      first_non_missing(
        longitude
      ),
    
    observation_year =
      first_non_missing(
        observation_year
      ),
    
    observation_date =
      first_non_missing(
        observation_date
      ),
    
    biome =
      first_non_missing(
        biome
      ),
    
    ecoregion =
      first_non_missing(
        ecoregion
      ),
    
    Kingdom =
      first_non_missing(
        Kingdom
      ),
    
    Phylum =
      first_non_missing(
        Phylum
      ),
    
    taxon_class =
      first_non_missing(
        taxon_class
      ),
    
    Predominant_land_use =
      first_non_missing(
        Predominant_land_use
      ),
    
    Use_intensity =
      first_non_missing(
        Use_intensity
      ),
    
    predicts_primary =
      first_non_missing(
        predicts_primary
      ),
    
    .groups =
      "drop"
  ) |>
  mutate(
    observation_year =
      as.integer(
        observation_year
      )
  )


write_csv_safe(
  site_data,
  file.path(
    DATA_DIR,
    "site_base_table.csv"
  )
)


# ----------------------------------------------------------------------
# 8. Spatial objects
# ----------------------------------------------------------------------

pts <- st_as_sf(
  site_data,
  coords =
    c(
      "longitude",
      "latitude"
    ),
  crs =
    4326,
  remove =
    FALSE
)


# IMPORTANT:
# st_buffer() on longitude/latitude with s2=TRUE interprets dist in metres.
buf <- st_buffer(
  pts,
  dist =
    BUFFER_RADIUS_M
)


# ----------------------------------------------------------------------
# 9. Determine all required HHLU years
# ----------------------------------------------------------------------
#
# Historical requirement:
#   FIRST_RS_YEAR -> observation year
#
# Forward requirement:
#   observation year -> t + max(FORWARD_YEARS)
#
# Years outside LAST_RS_YEAR are intentionally not extracted; those
# scenarios are subsequently marked unavailable.
# ----------------------------------------------------------------------

years_needed <- sort(
  unique(
    unlist(
      lapply(
        site_data$observation_year,
        function(y) {
          
          y2 <- min(
            LAST_RS_YEAR,
            y +
              max(
                FORWARD_YEARS
              )
          )
          
          seq(
            FIRST_RS_YEAR,
            y2
          )
        }
      )
    )
  )
)


message(
  "Required HHLU years: ",
  min(
    years_needed
  ),
  " - ",
  max(
    years_needed
  )
)


# ----------------------------------------------------------------------
# 10. Extract HHLU focal class + 3-km primary-vegetation fraction
# ----------------------------------------------------------------------

extract_year <- function(
    year
) {
  
  cache <- file.path(
    CACHE_DIR,
    paste0(
      "hhlu_site_year_",
      year,
      ".rds"
    )
  )
  
  if (
    file.exists(
      cache
    ) &&
    !OVERWRITE_EXTRACTIONS
  ) {
    
    message(
      "[CACHE] HHLU ",
      year
    )
    
    return(
      readRDS(
        cache
      )
    )
  }
  
  
  message(
    "[HHLU] extracting ",
    year
  )
  
  
  r <- terra::rast(
    discover_hhlu_class_file(
      year
    )
  )
  
  
  # Focal class
  focal_extract <- terra::extract(
    r,
    terra::vect(
      pts
    )
  )
  
  
  # terra::extract() can vary in returned column count.
  if (
    ncol(
      focal_extract
    ) == 1L
  ) {
    
    focal <- focal_extract[[1]]
    
  } else {
    
    focal <- focal_extract[[
      ncol(
        focal_extract
      )
    ]]
  }
  
  
  # 3-km class-1/2 proportion
  frac <- exactextractr::exact_extract(
    r,
    buf,
    fun =
      function(
    values,
    coverage_fraction
      ) {
        
        primary_fraction_function(
          values,
          coverage_fraction,
          HHLU_PRIMARY_CLASSES
        )
      },
    progress =
      FALSE
  )
  
  
  out <- site_data |>
    transmute(
      site_id,
      study_id,
      observation_year,
      
      year =
        as.integer(
          year
        ),
      
      focal_class =
        as.integer(
          focal
        ),
      
      focal_available =
        is.finite(
          focal
        ),
      
      focal_primary =
        is.finite(
          focal
        ) &
        as.integer(
          focal
        ) %in%
        HHLU_PRIMARY_CLASSES,
      
      buffer_primary_fraction =
        as.numeric(
          frac
        ),
      
      buffer_available =
        is.finite(
          frac
        )
    )
  
  
  saveRDS(
    out,
    cache
  )
  
  
  out
}


site_year <- bind_rows(
  lapply(
    years_needed,
    extract_year
  )
)


saveRDS(
  site_year,
  file.path(
    CACHE_DIR,
    "hhlu_site_year_all.rds"
  )
)


# ----------------------------------------------------------------------
# 11. Historical HHLU eligibility
# ----------------------------------------------------------------------
#
# Evaluate focal site only from:
#
#   FIRST_RS_YEAR -> observation year
#
# REQUIRE:
#
#   * complete focal HHLU coverage
#   * >= 50% of years in class 1/2
#   * no >2-year consecutive run outside class 1/2
#
# 3-km landscape threshold is NOT applied historically.
# ----------------------------------------------------------------------

history_long <- site_year |>
  filter(
    year >=
      FIRST_RS_YEAR,
    
    year <=
      observation_year
  ) |>
  arrange(
    site_id,
    year
  )


hist <- history_long |>
  group_by(
    site_id,
    study_id,
    observation_year
  ) |>
  summarise(
    history_start_year =
      FIRST_RS_YEAR,
    
    history_end_year =
      first(
        observation_year
      ),
    
    n_expected_years =
      first(
        observation_year
      ) -
      FIRST_RS_YEAR +
      1L,
    
    n_history_records =
      n_distinct(
        year
      ),
    
    n_history_available =
      sum(
        focal_available %in%
          TRUE,
        na.rm =
          TRUE
      ),
    
    n_history_primary =
      sum(
        focal_available %in%
          TRUE &
          focal_primary %in%
          TRUE,
        na.rm =
          TRUE
      ),
    
    history_complete =
      n_history_records ==
      n_expected_years &
      n_history_available ==
      n_expected_years,
    
    history_primary_fraction =
      ifelse(
        n_history_available > 0,
        n_history_primary /
          n_history_available,
        NA_real_
      ),
    
    max_consecutive_nonprimary =
      max_consecutive_nonprimary(
        focal_primary[
          focal_available %in%
            TRUE
        ]
      ),
    
    history_fraction_pass =
      history_complete &
      is.finite(
        history_primary_fraction
      ) &
      history_primary_fraction >=
      HISTORY_MIN_PRIMARY_FRACTION,
    
    history_run_pass =
      history_complete &
      is.finite(
        max_consecutive_nonprimary
      ) &
      max_consecutive_nonprimary <=
      HISTORY_MAX_CONSECUTIVE_NONPRIMARY,
    
    history_eligible =
      history_fraction_pass &
      history_run_pass,
    
    history_failure_reason =
      case_when(
        !history_complete ~
          "incomplete_history",
        
        !history_fraction_pass ~
          "historical_primary_fraction_below_threshold",
        
        !history_run_pass ~
          "historical_nonprimary_run_too_long",
        
        history_eligible ~
          "eligible",
        
        TRUE ~
          "unresolved"
      ),
    
    .groups =
      "drop"
  )


# ----------------------------------------------------------------------
# 12. Historical diagnostics
# ----------------------------------------------------------------------

hist_diag <- hist |>
  left_join(
    site_data |>
      select(
        site_id,
        biome,
        Kingdom
      ),
    by =
      "site_id"
  )


write_csv_safe(
  hist_diag,
  file.path(
    DATA_DIR,
    "historical_eligibility_site_level.csv"
  )
)


historical_by_biome <- hist_diag |>
  group_by(
    biome
  ) |>
  summarise(
    n_sites =
      n(),
    
    n_complete =
      sum(
        history_complete,
        na.rm =
          TRUE
      ),
    
    n_hist_eligible =
      sum(
        history_eligible,
        na.rm =
          TRUE
      ),
    
    pct_hist_eligible =
      ifelse(
        n_complete > 0,
        100 *
          n_hist_eligible /
          n_complete,
        NA_real_
      ),
    
    median_primary_fraction =
      median(
        history_primary_fraction[
          history_complete
        ],
        na.rm =
          TRUE
      ),
    
    q25_primary_fraction =
      safe_q(
        history_primary_fraction[
          history_complete
        ],
        0.25
      ),
    
    q75_primary_fraction =
      safe_q(
        history_primary_fraction[
          history_complete
        ],
        0.75
      ),
    
    median_max_nonprimary_run =
      median(
        max_consecutive_nonprimary[
          history_complete
        ],
        na.rm =
          TRUE
      ),
    
    n_fail_fraction =
      sum(
        history_failure_reason ==
          "historical_primary_fraction_below_threshold",
        na.rm =
          TRUE
      ),
    
    n_fail_run =
      sum(
        history_failure_reason ==
          "historical_nonprimary_run_too_long",
        na.rm =
          TRUE
      ),
    
    .groups =
      "drop"
  ) |>
  arrange(
    desc(
      pct_hist_eligible
    )
  )


write_csv_safe(
  historical_by_biome,
  file.path(
    DATA_DIR,
    "historical_eligibility_by_biome.csv"
  )
)


historical_failure_reasons <- hist_diag |>
  count(
    biome,
    history_failure_reason,
    name =
      "n_sites"
  ) |>
  group_by(
    biome
  ) |>
  mutate(
    proportion =
      n_sites /
      sum(
        n_sites
      )
  ) |>
  ungroup()


write_csv_safe(
  historical_failure_reasons,
  file.path(
    DATA_DIR,
    "historical_failure_reasons.csv"
  )
)


# ----------------------------------------------------------------------
# 13. Six HHLU scenario definitions
# ----------------------------------------------------------------------

scenarios <- make_scenario_definitions() |>
  mutate(
    historical_min_primary_fraction =
      HISTORY_MIN_PRIMARY_FRACTION,
    
    historical_max_consecutive_nonprimary =
      HISTORY_MAX_CONSECUTIVE_NONPRIMARY,
    
    historical_rule =
      paste0(
        ">=",
        HISTORY_MIN_PRIMARY_FRACTION *
          100,
        "% class 1/2 during ",
        FIRST_RS_YEAR,
        "->observation AND max consecutive non-primary years <=",
        HISTORY_MAX_CONSECUTIVE_NONPRIMARY
      )
  )


write_csv_safe(
  scenarios,
  file.path(
    DATA_DIR,
    "scenario_definitions.csv"
  )
)


# ----------------------------------------------------------------------
# 14. Evaluate one site under one HHLU scenario
# ----------------------------------------------------------------------

eval_one <- function(
    site_id_value,
    obs_year,
    buffer_km,
    threshold,
    forward_years
) {
  
  # --------------------------------------------------------------
  # A. Historical eligibility
  # --------------------------------------------------------------
  
  h <- hist |>
    filter(
      .data$site_id == site_id_value
    )
  
  if (nrow(h) == 0L) {
    return(
      tibble(
        available = FALSE,
        primary = NA,
        reason = "missing_history"
      )
    )
  }
  
  if (!isTRUE(h$history_complete[[1]])) {
    return(
      tibble(
        available = FALSE,
        primary = NA,
        reason = "incomplete_history"
      )
    )
  }
  
  if (!isTRUE(h$history_eligible[[1]])) {
    return(
      tibble(
        available = TRUE,
        primary = FALSE,
        reason = h$history_failure_reason[[1]]
      )
    )
  }
  
  # --------------------------------------------------------------
  # B. Current/future years
  # --------------------------------------------------------------
  
  req <- seq(
    obs_year,
    obs_year + forward_years
  )
  
  if (max(req) > LAST_RS_YEAR) {
    return(
      tibble(
        available = FALSE,
        primary = NA,
        reason = "future_window_outside_HHLU_period"
      )
    )
  }
  
  x <- site_year |>
    filter(
      .data$site_id == site_id_value,
      .data$year %in% req
    ) |>
    arrange(
      .data$year
    )
  
  if (n_distinct(x$year) != length(req)) {
    return(
      tibble(
        available = FALSE,
        primary = NA,
        reason = "missing_site_year_records"
      )
    )
  }
  
  if (any(!x$focal_available)) {
    return(
      tibble(
        available = FALSE,
        primary = NA,
        reason = "missing_focal_raster"
      )
    )
  }
  
  # --------------------------------------------------------------
  # C. Current/future focal class
  # --------------------------------------------------------------
  
  focal_ok <- all(
    x$focal_primary %in% TRUE
  )
  
  if (!focal_ok) {
    return(
      tibble(
        available = TRUE,
        primary = FALSE,
        reason = "current_or_future_focal_nonprimary"
      )
    )
  }
  
  # --------------------------------------------------------------
  # D. 3-km landscape rule
  # --------------------------------------------------------------
  
  if (buffer_km == 3) {
    
    if (any(!x$buffer_available)) {
      return(
        tibble(
          available = FALSE,
          primary = NA,
          reason = "missing_buffer_raster"
        )
      )
    }
    
    buffer_ok <- all(
      x$buffer_primary_fraction >= threshold
    )
    
    if (!buffer_ok) {
      return(
        tibble(
          available = TRUE,
          primary = FALSE,
          reason = "buffer_primary_fraction_below_threshold"
        )
      )
    }
  }
  
  tibble(
    available = TRUE,
    primary = TRUE,
    reason = "eligible"
  )
}

# ----------------------------------------------------------------------
# 15. Evaluate all six HHLU scenarios
# ----------------------------------------------------------------------

rs <- bind_rows(
  lapply(
    seq_len(
      nrow(
        scenarios
      )
    ),
    function(i) {
      
      s <- scenarios[
        i,
      ]
      
      
      message(
        "[SCENARIO] ",
        s$scenario_id[[1]]
      )
      
      
      ans <- map_dfr(
        seq_len(
          nrow(
            site_data
          )
        ),
        function(j) {
          
          z <- site_data[
            j,
          ]
          
          
          eval_one(
            site_id =
              z$site_id[[1]],
            
            obs_year =
              z$observation_year[[1]],
            
            buffer_km =
              s$buffer_km[[1]],
            
            threshold =
              s$threshold[[1]],
            
            forward_years =
              s$forward_years[[1]]
          )
        }
      )
      
      
      bind_cols(
        site_data,
        
        s[
          rep(
            1,
            nrow(
              site_data
            )
          ),
        ],
        
        ans
      )
    }
  )
)


# ----------------------------------------------------------------------
# 16. Add PREDICTS Primary-Minimal baseline
# ----------------------------------------------------------------------

pred <- site_data |>
  mutate(
    product =
      "PREDICTS",
    
    buffer_km =
      NA_real_,
    
    threshold =
      NA_real_,
    
    forward_years =
      NA_integer_,
    
    scenario_id =
      "PREDICTS",
    
    historical_min_primary_fraction =
      NA_real_,
    
    historical_max_consecutive_nonprimary =
      NA_integer_,
    
    historical_rule =
      NA_character_,
    
    spatial_rule =
      "PREDICTS label",
    
    future_rule =
      "PREDICTS label",
    
    available =
      TRUE,
    
    primary =
      predicts_primary,
    
    reason =
      ifelse(
        predicts_primary,
        "eligible",
        "evaluated_not_eligible"
      )
  )


# ----------------------------------------------------------------------
# 17. Final membership table
# ----------------------------------------------------------------------

membership <- bind_rows(
  pred,
  rs
) |>
  left_join(
    hist |>
      select(
        site_id,
        
        history_complete,
        history_primary_fraction,
        max_consecutive_nonprimary,
        history_fraction_pass,
        history_run_pass,
        history_eligible,
        history_failure_reason
      ),
    by =
      "site_id"
  ) |>
  mutate(
    reference_status =
      case_when(
        available %in%
          FALSE ~
          "unavailable",
        
        primary %in%
          TRUE ~
          "reference_primary_minimal",
        
        TRUE ~
          "not_reference"
      ),
    
    reference_change_vs_predicts =
      case_when(
        scenario_id ==
          "PREDICTS" ~
          "PREDICTS_baseline",
        
        available %in%
          FALSE ~
          "unavailable",
        
        primary %in%
          TRUE &
          predicts_primary %in%
          TRUE ~
          "PREDICTS_primary_retained",
        
        primary %in%
          FALSE &
          predicts_primary %in%
          TRUE ~
          "PREDICTS_primary_rejected_as_reference",
        
        primary %in%
          TRUE &
          predicts_primary %in%
          FALSE ~
          "new_HHLU_reference",
        
        primary %in%
          FALSE &
          predicts_primary %in%
          FALSE ~
          "non_reference_in_both",
        
        TRUE ~
          "unresolved"
      )
  )


saveRDS(
  membership,
  file.path(
    DATA_DIR,
    "reference_site_membership_long.rds"
  )
)


write_csv_safe(
  membership,
  file.path(
    DATA_DIR,
    "reference_site_membership_long.csv"
  )
)


# ----------------------------------------------------------------------
# 18. Main support summary
# ----------------------------------------------------------------------

reference_support <- membership |>
  group_by(
    scenario_id,
    product,
    buffer_km,
    threshold,
    forward_years
  ) |>
  summarise(
    n_total_sites =
      n_distinct(
        site_id
      ),
    
    n_total_studies =
      n_distinct(
        study_id
      ),
    
    n_evaluable_sites =
      n_distinct(
        site_id[
          available %in%
            TRUE
        ]
      ),
    
    n_evaluable_studies =
      n_distinct(
        study_id[
          available %in%
            TRUE
        ]
      ),
    
    n_reference_sites =
      n_distinct(
        site_id[
          available %in%
            TRUE &
            primary %in%
            TRUE
        ]
      ),
    
    n_reference_studies =
      n_distinct(
        study_id[
          available %in%
            TRUE &
            primary %in%
            TRUE
        ]
      ),
    
    n_new_HHLU_references =
      n_distinct(
        site_id[
          available %in%
            TRUE &
            primary %in%
            TRUE &
            predicts_primary %in%
            FALSE
        ]
      ),
    
    n_lost_PREDICTS_references =
      n_distinct(
        site_id[
          available %in%
            TRUE &
            primary %in%
            FALSE &
            predicts_primary %in%
            TRUE
        ]
      ),
    
    n_unavailable_sites =
      n_distinct(
        site_id[
          available %in%
            FALSE
        ]
      ),
    
    .groups =
      "drop"
  )


write_csv_safe(
  reference_support,
  file.path(
    DATA_DIR,
    "reference_support_summary.csv"
  )
)


# ----------------------------------------------------------------------
# 19. Scenario failure reasons
# ----------------------------------------------------------------------

scenario_failure_reasons <- membership |>
  count(
    scenario_id,
    reason,
    available,
    primary,
    name =
      "n_sites"
  ) |>
  group_by(
    scenario_id
  ) |>
  mutate(
    proportion =
      n_sites /
      sum(
        n_sites
      )
  ) |>
  ungroup()


write_csv_safe(
  scenario_failure_reasons,
  file.path(
    DATA_DIR,
    "scenario_failure_reasons.csv"
  )
)


# ----------------------------------------------------------------------
# 20. Scenario x biome support
# ----------------------------------------------------------------------

support_by_biome <- membership |>
  group_by(
    scenario_id,
    biome
  ) |>
  summarise(
    n_sites =
      n_distinct(
        site_id
      ),
    
    n_studies =
      n_distinct(
        study_id
      ),
    
    n_reference_sites =
      n_distinct(
        site_id[
          available %in%
            TRUE &
            primary %in%
            TRUE
        ]
      ),
    
    n_reference_studies =
      n_distinct(
        study_id[
          available %in%
            TRUE &
            primary %in%
            TRUE
        ]
      ),
    
    .groups =
      "drop"
  )


write_csv_safe(
  support_by_biome,
  file.path(
    DATA_DIR,
    "reference_support_by_biome.csv"
  )
)


# ----------------------------------------------------------------------
# 21. Sanity checks
# ----------------------------------------------------------------------

expected_scenarios <- c(
  "PREDICTS",
  scenarios$scenario_id
)


observed_scenarios <- sort(
  unique(
    membership$scenario_id
  )
)


missing_scenarios <- setdiff(
  expected_scenarios,
  observed_scenarios
)


if (
  length(
    missing_scenarios
  ) > 0L
) {
  stop(
    "Missing expected scenarios: ",
    paste(
      missing_scenarios,
      collapse =
        ", "
    )
  )
}


n_ref_by_scenario <- membership |>
  filter(
    available %in%
      TRUE,
    primary %in%
      TRUE
  ) |>
  count(
    scenario_id,
    name =
      "n_reference_sites"
  )


print(
  n_ref_by_scenario,
  n =
    Inf
)


# HHLU scenario hierarchy should generally be progressively restrictive.
# We do not enforce it as a hard stop because fwd2 availability can interact
# with year support, but output it for immediate inspection.

hierarchy <- reference_support |>
  filter(
    product ==
      "HHLU"
  ) |>
  arrange(
    forward_years,
    buffer_km,
    threshold
  ) |>
  select(
    scenario_id,
    n_reference_sites,
    n_reference_studies
  )


write_csv_safe(
  hierarchy,
  file.path(
    DATA_DIR,
    "scenario_reference_hierarchy.csv"
  )
)


message(
  "\n============================================================"
)

message(
  "STEP 01 COMPLETE"
)

message(
  "Sites: ",
  nrow(
    site_data
  )
)

message(
  "Studies: ",
  n_distinct(
    site_data$study_id
  )
)

message(
  "Historical HHLU eligible sites: ",
  sum(
    hist$history_eligible,
    na.rm =
      TRUE
  ),
  " / ",
  nrow(
    hist
  )
)

message(
  "\nInspect before Step 02:"
)

message(
  "  ",
  file.path(
    DATA_DIR,
    "historical_eligibility_by_biome.csv"
  )
)

message(
  "  ",
  file.path(
    DATA_DIR,
    "scenario_failure_reasons.csv"
  )
)

message(
  "  ",
  file.path(
    DATA_DIR,
    "reference_support_summary.csv"
  )
)

message(
  "  ",
  file.path(
    DATA_DIR,
    "scenario_reference_hierarchy.csv"
  )
)

message(
  "============================================================\n"
)
