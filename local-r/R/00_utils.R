# ======================================================================
# Shared helpers for BII HHLU global-forest pipeline
# ======================================================================

normalise_text <- function(x) {
  y <- trimws(as.character(x))
  y[is.na(y) | y == ""] <- NA_character_
  y
}

first_existing <- function(data, candidates, label, required = TRUE) {
  hit <- candidates[candidates %in% names(data)]
  if (length(hit)) return(hit[[1]])
  if (required) stop("Could not identify ", label, ". Tried: ",
                     paste(candidates, collapse = ", "))
  NA_character_
}

first_non_missing <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(NA)
  x[[1]]
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else mean(x)
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) NA_real_ else sd(x)
}

safe_q <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else
    as.numeric(quantile(x, p, na.rm = TRUE, names = FALSE))
}

safe_divide <- function(a, b) {
  ifelse(is.finite(b) & b > 0, a / b, NA_real_)
}

safe_n_distinct <- function(x) {
  dplyr::n_distinct(x[!is.na(x)])
}

parse_predicts_sample_midpoint <- function(x) {
  if (inherits(x, "Date")) return(as.Date(x))
  if (inherits(x, "POSIXct") || inherits(x, "POSIXlt")) return(as.Date(x))
  if (is.numeric(x)) return(as.Date(x, origin = "1970-01-01"))
  z <- trimws(as.character(x))
  z[is.na(z) | z == ""] <- NA_character_
  z <- gsub("--+", "-", z)
  z <- substr(z, 1, 10)
  suppressWarnings(as.Date(z, format = "%Y-%m-%d"))
}

make_scenario_definitions <- function() {
  dplyr::bind_rows(
    tidyr::crossing(
      product = "HHLU",
      buffer_km = 0,
      threshold = NA_real_,
      forward_years = FORWARD_YEARS
    ),
    tidyr::crossing(
      product = "HHLU",
      buffer_km = 3,
      threshold = BUFFER_THRESHOLDS,
      forward_years = FORWARD_YEARS
    )
  ) |>
    dplyr::mutate(
      scenario_id = paste0(
        "HHLU_", buffer_km, "km_",
        ifelse(is.na(threshold), "NA",
               paste0(round(threshold * 100), "pct")),
        "_fwd", forward_years
      ),
      historical_rule =
        "focal HHLU class 1/2 every year 2000->observation",
      spatial_rule = dplyr::if_else(
        buffer_km == 0,
        "focal pixel only",
        paste0(buffer_km, " km class1/2 fraction >= ",
               round(100 * threshold), "%")
      ),
      future_rule = dplyr::if_else(
        forward_years == 0,
        "evaluate at observation year",
        paste0("evaluate at observation year through t+", forward_years)
      )
    )
}

discover_hhlu_class_file <- function(year) {
  ff <- list.files(
    HHLU_CLASS_ROOT, recursive = TRUE, full.names = TRUE,
    pattern = "\\.(tif|tiff)$", ignore.case = TRUE
  )
  hit <- ff[
    grepl(
      paste0("^hhlu_global_0\\.004degree_epsg\\.4326_", year, "_v2"),
      basename(ff), ignore.case = TRUE
    )
  ]
  if (length(hit) != 1L) {
    stop("Expected exactly one HHLU class raster for ", year,
         "; found ", length(hit))
  }
  hit[[1]]
}

discover_hhlu_fraction_file <- function(class_name, year) {
  # Search the class subfolder first, then the full root.
  dirs <- c(
    file.path(HHLU_FRACTION_ROOT, class_name),
    HHLU_FRACTION_ROOT
  )
  ff <- unique(unlist(lapply(
    dirs[file.exists(dirs)],
    list.files,
    recursive = TRUE, full.names = TRUE,
    pattern = "\\.(tif|tiff)$", ignore.case = TRUE
  )))
  if (!length(ff)) stop("No HHLU fraction files found for ", class_name)

  b <- tolower(basename(ff))
  cl <- tolower(class_name)

  # Require class token and year. This is intentionally permissive about
  # filename punctuation because the existing local products have already
  # been used successfully in previous scripts.
  hit <- ff[
    grepl(cl, b, fixed = TRUE) &
      grepl(as.character(year), b, fixed = TRUE)
  ]
  if (length(hit) != 1L) {
    stop("Expected exactly one HHLU fraction file for class=", class_name,
         " year=", year, "; found ", length(hit),
         "\nCandidates:\n", paste(hit, collapse = "\n"))
  }
  hit[[1]]
}

discover_worldpop_file <- function(year) {
  year_dir <- file.path(WORLDPOP_ROOT, as.character(year))
  roots <- c(year_dir, WORLDPOP_ROOT)
  ff <- unique(unlist(lapply(
    roots[file.exists(roots)],
    list.files,
    recursive = TRUE, full.names = TRUE,
    pattern = "\\.(tif|tiff)$", ignore.case = TRUE
  )))
  hit <- ff[grepl(as.character(year), basename(ff), fixed = TRUE)]
  if (!length(hit)) stop("No WorldPop raster found for ", year)

  # Prefer filenames containing population/count/pop.
  score <- grepl("pop|population|ppp", basename(hit), ignore.case = TRUE)
  if (sum(score) == 1L) return(hit[score][[1]])
  if (length(hit) == 1L) return(hit[[1]])
  stop("Ambiguous WorldPop files for ", year, ":\n",
       paste(hit, collapse = "\n"))
}

discover_glad_file <- function(year) {
  ff <- list.files(
    GLAD_ROOT, recursive = TRUE, full.names = TRUE,
    pattern = "\\.(tif|tiff)$", ignore.case = TRUE
  )
  if (!length(ff)) stop("No GLAD/GLCLU rasters found under ", GLAD_ROOT)
  hit <- ff[grepl(as.character(year), basename(ff), fixed = TRUE)]
  if (length(hit) == 1L) return(hit[[1]])
  if (!length(hit)) {
    # Some GLCLU releases are static/multiyear and omit year from basename.
    if (length(ff) == 1L) return(ff[[1]])
    stop("No unambiguous GLAD/GLCLU raster found for ", year)
  }
  stop("Ambiguous GLAD/GLCLU files for ", year, ":\n",
       paste(hit, collapse = "\n"))
}

primary_fraction_function <- function(values, coverage_fraction,
                                      primary_classes = HHLU_PRIMARY_CLASSES) {
  values <- as.numeric(unlist(values, use.names = FALSE))
  coverage_fraction <- as.numeric(unlist(coverage_fraction, use.names = FALSE))
  ok <- is.finite(values) & is.finite(coverage_fraction)
  if (!any(ok)) return(NA_real_)
  den <- sum(coverage_fraction[ok], na.rm = TRUE)
  if (!is.finite(den) || den <= 0) return(NA_real_)
  sum(coverage_fraction[ok] * (values[ok] %in% primary_classes),
      na.rm = TRUE) / den
}

standardise_predicts <- function(pr_raw) {
  lat_col <- first_existing(pr_raw, c("Latitude","latitude","Lat","lat"),
                            "latitude")
  lon_col <- first_existing(
    pr_raw, c("Longitude","longitude","Lon","Long","lon","long"),
    "longitude"
  )
  biome_col <- first_existing(pr_raw, c("Biome","Biome.x"), "biome")
  study_col <- first_existing(
    pr_raw, c("SS","Source_ID","Study_ID","study_id"), "study identifier"
  )
  site_col <- first_existing(
    pr_raw, c("SSBS","Site_ID","site_id","ll"),
    "site identifier", required = FALSE
  )
  ecoregion_col <- first_existing(
    pr_raw, c("Ecoregion","Ecoregion.x","ECO_NAME"),
    "ecoregion", required = FALSE
  )
  kingdom_col <- first_existing(
    pr_raw, c("Kingdom"), "Kingdom", required = FALSE
  )
  phylum_col <- first_existing(
    pr_raw, c("Phylum"), "Phylum", required = FALSE
  )
  class_col <- first_existing(
    pr_raw, c("Class"), "Class", required = FALSE
  )
  date_col <- first_existing(
    pr_raw, c("Sample_midpoint"), "observation date"
  )

  if (!all(c("Predominant_land_use","Use_intensity") %in% names(pr_raw))) {
    stop("PREDICTS missing Predominant_land_use / Use_intensity")
  }

  obs_date <- parse_predicts_sample_midpoint(pr_raw[[date_col]])
  obs_year <- suppressWarnings(as.integer(format(obs_date, "%Y")))

  site_id <- if (!is.na(site_col)) normalise_text(pr_raw[[site_col]]) else
    rep(NA_character_, nrow(pr_raw))
  miss <- is.na(site_id)
  site_id[miss] <- paste0(
    sprintf("%.7f", as.numeric(pr_raw[[lat_col]][miss])),
    "_",
    sprintf("%.7f", as.numeric(pr_raw[[lon_col]][miss]))
  )

  pr_raw |>
    dplyr::mutate(
      latitude = suppressWarnings(as.numeric(.data[[lat_col]])),
      longitude = suppressWarnings(as.numeric(.data[[lon_col]])),
      observation_date = obs_date,
      observation_year = obs_year,
      biome = normalise_text(.data[[biome_col]]),
      ecoregion = if (!is.na(ecoregion_col))
        normalise_text(.data[[ecoregion_col]]) else NA_character_,
      study_id = normalise_text(.data[[study_col]]),
      site_id = site_id,
      Kingdom = if (!is.na(kingdom_col))
        normalise_text(.data[[kingdom_col]]) else NA_character_,
      Phylum = if (!is.na(phylum_col))
        normalise_text(.data[[phylum_col]]) else NA_character_,
      taxon_class = if (!is.na(class_col))
        normalise_text(.data[[class_col]]) else NA_character_,
      predicts_primary =
        Predominant_land_use == "Primary vegetation" &
        Use_intensity == "Minimal use"
    )
}

write_csv_safe <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(x, path, na = "")
  message("[WRITE] ", path)
}

# Model transforms ------------------------------------------------------

transform_ra <- function(y) {
  if (RA_TRANSFORM == "log1p") return(log1p(y))
  y
}

transform_cs <- function(y) {
  if (CS_TRANSFORM == "logit") {
    z <- pmin(1 - CS_EPS, pmax(CS_EPS, y))
    return(qlogis(z))
  }
  y
}

# Grouped fold assignment by whole studies.
make_group_folds <- function(studies, k = CV_FOLDS, seed = CV_SEED) {
  u <- unique(as.character(studies))
  set.seed(seed)
  u <- sample(u)
  kk <- min(k, length(u))
  fold <- rep(seq_len(kk), length.out = length(u))
  stats::setNames(fold, u)
}
