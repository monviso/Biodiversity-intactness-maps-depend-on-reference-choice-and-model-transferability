#!/usr/bin/env Rscript

# Within-study spatial separation audit for BII reference scenarios.
#
# Required inputs:
#   1) the long BII target table (one row per site and target/scenario), and
#   2) a long reference-membership table. The membership table may either
#      contain an explicit reference flag or contain reference rows only.
#
# Distances and 500 m cells are calculated independently within each study in
# a local azimuthal-equidistant CRS, avoiding the use of longitude/latitude as
# if they were metres.

suppressPackageStartupMessages({
  library(data.table)
  library(sf)
  library(ggplot2)
})

source(file.path("R", "00_config.R"))

# ============================= USER SETTINGS ============================= #

TARGET_FILE <- file.path(DIRS$step04, "data", "bii_PRIMARY_reference_pools_raw.csv")

# Long membership file used when building the reference scenarios. It must
# contain site_id plus a scenario identifier. If it lists reference sites
# only, leave MEMBERSHIP_ROWS_ARE_REFERENCES = TRUE.
MEMBERSHIP_FILE <- file.path(DIRS$step04, "data", "02_reference_membership.csv")
MEMBERSHIP_ROWS_ARE_REFERENCES <- TRUE

OUTPUT_DIR <- file.path(ANALYSIS_ROOT, "06b_spatial_audit")



CELL_SIZE_M <- 100
DISTANCE_BREAKS_M <- c(100, 500, 1000, 2000, 5000, 10000)

# Descriptive flags only; no records are automatically removed.
POOR_SEPARATION_DISTANCE_M <- 500
POOR_SEPARATION_PERCENT <- 50

# PREDICTS primary-minimal membership can be reconstructed from these labels.
PREDICTS_PRIMARY_LABEL <- "Primary vegetation"
PREDICTS_MINIMAL_LABEL <- "Minimal use"

# ======================================================================== #

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

first_present <- function(nms, choices, required = TRUE, label = "column") {
  hit <- choices[choices %chin% nms]
  if (length(hit)) return(hit[[1]])
  if (required) {
    stop(label, " not found. Tried: ", paste(choices, collapse = ", "), call. = FALSE)
  }
  NA_character_
}

as_reference_flag <- function(x) {
  if (is.logical(x)) return(x)
  if (is.numeric(x)) return(!is.na(x) & x != 0)
  y <- tolower(trimws(as.character(x)))
  out <- rep(NA, length(y))
  out[y %chin% c("true", "t", "1", "yes", "y", "reference", "ref", "eligible")] <- TRUE
  out[y %chin% c("false", "f", "0", "no", "n", "non-reference", "non_reference",
                 "not reference", "not_reference", "ineligible")] <- FALSE
  out
}

canonical_target <- function(x) {
  x <- trimws(as.character(x))
  x[toupper(x) %chin% c("PREDICTS", "PRIMARY", "PREDICTS_PRIMARY")] <- "PREDICTS"
  x
}

message("[1/7] Reading target table")
target <- fread(TARGET_FILE, showProgress = TRUE)

site_col <- first_present(names(target), c("site_id", "SiteID", "site"), label = "site ID")
study_col <- first_present(names(target), c("study_id", "StudyID", "SS", "study"), label = "study ID")
lat_col <- first_present(names(target), c("latitude", "Latitude", "lat", "LAT"), label = "latitude")
lon_col <- first_present(names(target), c("longitude", "Longitude", "lon", "long", "LON"), label = "longitude")
target_col <- first_present(
  names(target),
  c("target_id", "target_label", "scenario_id", "source_scenario_id"),
  label = "target/scenario ID"
)

setnames(target, c(site_col, study_col, lat_col, lon_col, target_col),
         c("site_id", "study_id", "latitude", "longitude", "target_id"),
         skip_absent = TRUE)

target[, `:=`(
  site_id = as.character(site_id),
  study_id = as.character(study_id),
  target_id = canonical_target(target_id),
  latitude = as.numeric(latitude),
  longitude = as.numeric(longitude)
)]

target <- unique(target[is.finite(latitude) & is.finite(longitude) &
                          nzchar(site_id) & nzchar(study_id) & nzchar(target_id)],
                 by = c("study_id", "site_id", "target_id"))

if (!nrow(target)) stop("No valid site-target rows remain after input validation.", call. = FALSE)

message("[2/7] Building reference membership")
membership_parts <- list()

# Derive the traditional PREDICTS definition directly when labels are present.
if (all(c("Predominant_land_use", "Use_intensity") %chin% names(target))) {
  pred <- unique(target[target_id == "PREDICTS",
                        .(study_id, site_id, target_id,
                          is_reference =
                            trimws(Predominant_land_use) == PREDICTS_PRIMARY_LABEL &
                            trimws(Use_intensity) == PREDICTS_MINIMAL_LABEL)])
  membership_parts[["PREDICTS"]] <- pred
}

if (file.exists(MEMBERSHIP_FILE)) {
  mem <- fread(MEMBERSHIP_FILE, showProgress = TRUE)
  mem_site <- first_present(names(mem), c("site_id", "SiteID", "site"), label = "membership site ID")
  mem_study <- first_present(names(mem), c("study_id", "StudyID", "SS", "study"),
                             required = FALSE)
  mem_target <- first_present(
    names(mem),
    c("target_id", "target_label", "scenario_id", "source_scenario_id", "scenario"),
    label = "membership target/scenario ID"
  )
  ref_col <- first_present(
    names(mem),
    c("is_reference", "reference_eligible", "is_primary_minimal", "eligible_reference",
      "reference_flag", "is_ref", "reference"),
    required = FALSE
  )
  
  setnames(mem, mem_site, "site_id")
  setnames(mem, mem_target, "target_id")
  if (!is.na(mem_study)) setnames(mem, mem_study, "study_id")
  
  mem[, `:=`(site_id = as.character(site_id), target_id = canonical_target(target_id))]
  
  if (is.na(mem_study)) {
    site_study <- unique(target[, .(site_id, study_id)])
    duplicated_sites <- site_study[, .N, by = site_id][N > 1]
    if (nrow(duplicated_sites)) {
      stop("Membership lacks study_id and some site_id values occur in multiple studies.", call. = FALSE)
    }
    mem <- merge(mem, site_study, by = "site_id", all.x = TRUE)
  } else {
    mem[, study_id := as.character(study_id)]
  }
  
  if (is.na(ref_col)) {
    if (!MEMBERSHIP_ROWS_ARE_REFERENCES) {
      stop("Membership lacks a reference flag and MEMBERSHIP_ROWS_ARE_REFERENCES is FALSE.",
           call. = FALSE)
    }
    mem[, is_reference := TRUE]
  } else {
    mem[, is_reference := as_reference_flag(get(ref_col))]
    if (anyNA(mem$is_reference)) {
      bad <- unique(mem[is.na(is_reference), get(ref_col)])
      stop("Unrecognised values in membership reference flag: ",
           paste(head(bad, 10), collapse = ", "), call. = FALSE)
    }
  }
  
  membership_parts[["SCENARIOS"]] <- unique(
    mem[nzchar(site_id) & nzchar(study_id) & nzchar(target_id),
        .(study_id, site_id, target_id, is_reference)]
  )
}

if (!length(membership_parts)) {
  stop("No reference membership could be constructed. Check MEMBERSHIP_FILE and PREDICTS labels.",
       call. = FALSE)
}

membership <- rbindlist(membership_parts, use.names = TRUE, fill = TRUE)

# A repeated membership key with conflicting values is an input error.
conflict <- membership[, uniqueN(is_reference), by = .(study_id, site_id, target_id)][V1 > 1]
if (nrow(conflict)) {
  fwrite(conflict, file.path(OUTPUT_DIR, "ERROR_conflicting_reference_membership.csv"))
  stop("Conflicting reference flags found; see ERROR_conflicting_reference_membership.csv.",
       call. = FALSE)
}
membership <- membership[, .(is_reference = any(is_reference)),
                         by = .(study_id, site_id, target_id)]

audit <- merge(target, membership,
               by = c("study_id", "site_id", "target_id"), all.x = TRUE)

# If the membership file contains reference rows only, unmatched eligible rows
# are explicitly non-reference. Do not apply this rule to PREDICTS unless its
# labels were successfully reconstructed.
listed_targets <- unique(membership$target_id)
audit[target_id %chin% listed_targets & is.na(is_reference), is_reference := FALSE]

missing_membership <- unique(audit[is.na(is_reference), .(target_id, study_id, site_id)])
if (nrow(missing_membership)) {
  fwrite(missing_membership,
         file.path(OUTPUT_DIR, "ERROR_sites_without_reference_membership.csv"))
  stop(
    "Reference status remains unknown for ", nrow(missing_membership),
    " site-target rows. See ERROR_sites_without_reference_membership.csv. ",
    "If your membership table lists reference rows only, set ",
    "MEMBERSHIP_ROWS_ARE_REFERENCES <- TRUE.", call. = FALSE
  )
}

message("[3/7] Creating study-local metric coordinates and 500 m cells")

project_one_study <- function(d) {
  lat0 <- mean(d$latitude, na.rm = TRUE)
  lon0 <- mean(d$longitude, na.rm = TRUE)
  crs_local <- sprintf(
    "+proj=aeqd +lat_0=%.10f +lon_0=%.10f +datum=WGS84 +units=m +no_defs",
    lat0, lon0
  )
  pts <- st_as_sf(d, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE)
  xy <- st_coordinates(st_transform(pts, crs_local))
  d[, `:=`(
    x_m = xy[, 1],
    y_m = xy[, 2],
    cell_x = floor(xy[, 1] / CELL_SIZE_M),
    cell_y = floor(xy[, 2] / CELL_SIZE_M)
  )]
  d[, cell_id_500m := paste(study_id, cell_x, cell_y, sep = "__")]
  d
}

# Coordinates depend only on study/site, not scenario; project once.
coords <- unique(audit[, .(study_id, site_id, latitude, longitude)])
coords <- rbindlist(lapply(split(coords, coords$study_id), project_one_study),
                    use.names = TRUE)
audit <- merge(
  audit[, !c("latitude", "longitude"), with = FALSE],
  coords,
  by = c("study_id", "site_id"),
  all.x = TRUE
)

message("[4/7] Calculating nearest opposite-status distances")

nearest_opposite <- function(d) {
  ref_idx <- which(d$is_reference)
  non_idx <- which(!d$is_reference)
  d[, `:=`(nearest_opposite_distance_m = NA_real_, nearest_opposite_site_id = NA_character_)]
  
  if (!length(ref_idx) || !length(non_idx)) return(d)
  
  dx <- outer(d$x_m[ref_idx], d$x_m[non_idx], "-")
  dy <- outer(d$y_m[ref_idx], d$y_m[non_idx], "-")
  dm <- sqrt(dx^2 + dy^2)
  
  ref_nearest_col <- max.col(-dm, ties.method = "first")
  non_nearest_row <- max.col(-t(dm), ties.method = "first")
  
  d[ref_idx, `:=`(
    nearest_opposite_distance_m = dm[cbind(seq_along(ref_idx), ref_nearest_col)],
    nearest_opposite_site_id = d$site_id[non_idx[ref_nearest_col]]
  )]
  d[non_idx, `:=`(
    nearest_opposite_distance_m = dm[cbind(non_nearest_row, seq_along(non_idx))],
    nearest_opposite_site_id = d$site_id[ref_idx[non_nearest_row]]
  )]
  d
}

audit <- rbindlist(
  lapply(split(audit, interaction(audit$target_id, audit$study_id, drop = TRUE)),
         nearest_opposite),
  use.names = TRUE
)

audit[, reference_status := fifelse(is_reference, "reference", "non_reference")]

message("[5/7] Summarising separation and mixed 500 m cells")

cell_audit <- audit[, .(
  n_sites = uniqueN(site_id),
  n_reference = uniqueN(site_id[is_reference]),
  n_non_reference = uniqueN(site_id[!is_reference]),
  reference_site_ids = paste(sort(unique(site_id[is_reference])), collapse = " | "),
  non_reference_site_ids = paste(sort(unique(site_id[!is_reference])), collapse = " | ")
), by = .(target_id, study_id, cell_id_500m, cell_x, cell_y)]

cell_audit[, mixed_reference_cell := n_reference > 0 & n_non_reference > 0]

threshold_names <- paste0("pct_sites_nearest_lt_", DISTANCE_BREAKS_M, "m")

study_summary <- audit[, {
  z <- nearest_opposite_distance_m
  valid_z <- z[is.finite(z)]
  threshold_values <- if (length(valid_z)) {
    vapply(DISTANCE_BREAKS_M, function(b) 100 * mean(valid_z < b), numeric(1))
  } else {
    rep(NA_real_, length(DISTANCE_BREAKS_M))
  }
  names(threshold_values) <- threshold_names
  
  mixed <- cell_audit[target_id == .BY$target_id & study_id == .BY$study_id]
  
  c(list(
    n_sites = uniqueN(site_id),
    n_reference = uniqueN(site_id[is_reference]),
    n_non_reference = uniqueN(site_id[!is_reference]),
    n_unique_500m_cells = uniqueN(cell_id_500m),
    n_mixed_500m_cells = sum(mixed$mixed_reference_cell),
    pct_cells_mixed = if (nrow(mixed)) 100 * mean(mixed$mixed_reference_cell) else NA_real_,
    n_sites_in_mixed_cells = uniqueN(site_id[cell_id_500m %chin%
                                               mixed[mixed_reference_cell == TRUE,
                                                     cell_id_500m]]),
    min_opposite_distance_m = if (length(valid_z)) min(valid_z) else NA_real_,
    median_opposite_distance_m = if (length(valid_z)) median(valid_z) else NA_real_,
    mean_opposite_distance_m = if (length(valid_z)) mean(valid_z) else NA_real_,
    max_opposite_distance_m = if (length(valid_z)) max(valid_z) else NA_real_
  ), as.list(threshold_values))
}, by = .(target_id, study_id)]

primary_pct_col <- paste0("pct_sites_nearest_lt_", POOR_SEPARATION_DISTANCE_M, "m")
study_summary[, `:=`(
  has_both_statuses = n_reference > 0 & n_non_reference > 0,
  poor_distance_separation =
    get(primary_pct_col) >= POOR_SEPARATION_PERCENT,
  any_mixed_500m_cell = n_mixed_500m_cells > 0,
  insufficient_spatial_contrast =
    !(n_reference > 0 & n_non_reference > 0) |
    get(primary_pct_col) >= POOR_SEPARATION_PERCENT
)]

overall_summary <- study_summary[, .(
  n_studies = uniqueN(study_id),
  n_studies_with_both_statuses = sum(has_both_statuses),
  n_studies_with_mixed_cells = sum(any_mixed_500m_cell, na.rm = TRUE),
  pct_studies_with_mixed_cells = 100 * mean(any_mixed_500m_cell, na.rm = TRUE),
  n_studies_flagged_poor_separation = sum(insufficient_spatial_contrast, na.rm = TRUE),
  pct_studies_flagged_poor_separation =
    100 * mean(insufficient_spatial_contrast, na.rm = TRUE),
  median_of_study_median_distance_m = median(median_opposite_distance_m, na.rm = TRUE),
  median_pct_sites_nearest_lt_500m = median(pct_sites_nearest_lt_500m, na.rm = TRUE)
), by = target_id]

message("[6/7] Writing audit tables")
fwrite(audit[, .(
  target_id, study_id, site_id, latitude, longitude, is_reference,
  reference_status, x_m, y_m, cell_x, cell_y, cell_id_500m,
  nearest_opposite_site_id, nearest_opposite_distance_m
)], file.path(OUTPUT_DIR, "within_study_distance_audit.csv"))

fwrite(study_summary,
       file.path(OUTPUT_DIR, "study_scenario_spatial_summary.csv"))
fwrite(cell_audit,
       file.path(OUTPUT_DIR, "shared_500m_cell_audit.csv"))
fwrite(study_summary[, .(
  target_id, study_id, n_sites, n_reference, n_non_reference,
  n_unique_500m_cells, n_mixed_500m_cells, pct_cells_mixed,
  min_opposite_distance_m, median_opposite_distance_m,
  pct_sites_nearest_lt_500m, has_both_statuses,
  poor_distance_separation, any_mixed_500m_cell,
  insufficient_spatial_contrast
)], file.path(OUTPUT_DIR, "study_predictor_contrast_flags.csv"))
fwrite(overall_summary,
       file.path(OUTPUT_DIR, "distance_audit_summary.csv"))

settings <- data.table(
  setting = c("target_file", "membership_file", "membership_rows_are_references",
              "cell_size_m", "distance_breaks_m", "poor_separation_distance_m",
              "poor_separation_percent"),
  value = c(TARGET_FILE, MEMBERSHIP_FILE, MEMBERSHIP_ROWS_ARE_REFERENCES,
            CELL_SIZE_M, paste(DISTANCE_BREAKS_M, collapse = ";"),
            POOR_SEPARATION_DISTANCE_M, POOR_SEPARATION_PERCENT)
)
fwrite(settings, file.path(OUTPUT_DIR, "spatial_audit_settings.csv"))

message("[7/7] Creating diagnostic figures")

plot_dt <- audit[is.finite(nearest_opposite_distance_m)]
plot_dt[, distance_plot_m := pmin(nearest_opposite_distance_m, 10000)]

p1 <- ggplot(plot_dt, aes(x = distance_plot_m)) +
  geom_histogram(bins = 50, fill = "#2C7FB8", colour = "white", linewidth = 0.15) +
  geom_vline(
    xintercept = 500,
    linetype = "solid",
    colour = "#D7301F"
  ) +
  geom_vline(
    xintercept = 1000,
    linetype = "dashed",
    colour = "#636363"
  )+
  facet_wrap(~target_id, scales = "free_y") +
  scale_x_continuous(labels = scales::label_number(big.mark = ",")) +
  labs(
    title = "Nearest within-study reference/non-reference distances",
    subtitle = "Distances above 10 km are displayed at 10 km",
    x = "Nearest opposite-status distance (m)", y = "Number of sites"
  ) +
  theme_bw(base_size = 10) +
  theme(strip.text = element_text(size = 7), axis.text.x = element_text(angle = 45, hjust = 1))
p1
ggsave(filename = file.path(OUTPUT_DIR, "Figure_distance_distributions_by_scenario.png"),
       plot = p1, width = 14, height = 10, units = "in", dpi = 300, bg = "white")

p2 <- ggplot(study_summary[has_both_statuses == TRUE],
             aes(x = reorder(target_id, pct_sites_nearest_lt_500m, median, na.rm = TRUE),
                 y = pct_sites_nearest_lt_500m)) +
  geom_boxplot(fill = "#9ECAE1", outlier.alpha = 0.25) +
  geom_hline(yintercept = POOR_SEPARATION_PERCENT, linetype = "dashed",
             colour = "#D7301F") +
  coord_flip() +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  labs(
    title = "Within-study proximity of reference and non-reference sites",
    subtitle = paste0("Percentage whose nearest opposite-status site is <",
                      POOR_SEPARATION_DISTANCE_M, " m"),
    x = "Reference scenario", y = "Sites below distance threshold (%)"
  ) +
  theme_bw(base_size = 11)

p2
ggsave(filename = file.path(OUTPUT_DIR, "Figure_close_site_percentage_by_scenario.png"),
       plot = p2, width = 11, height = 7, units = "in", dpi = 300, bg = "white")

p3 <- ggplot(study_summary[has_both_statuses == TRUE],
             aes(x = reorder(target_id, pct_cells_mixed, median, na.rm = TRUE),
                 y = pct_cells_mixed)) +
  geom_boxplot(fill = "#FDAE6B", outlier.alpha = 0.25) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  labs(
    title = "Reference/non-reference sharing of 500 m predictor cells",
    x = "Reference scenario", y = "Mixed-status 500 m cells (%)"
  ) +
  theme_bw(base_size = 11)
p3
ggsave(filename = file.path(OUTPUT_DIR, "Figure_shared_500m_cells_by_scenario.png"),
       plot = p3, width = 11, height = 7, units = "in", dpi = 300, bg = "white")

message("Spatial audit complete: ", normalizePath(OUTPUT_DIR, winslash = "/"))
message("No observations were removed. Review study_predictor_contrast_flags.csv before modelling.")
