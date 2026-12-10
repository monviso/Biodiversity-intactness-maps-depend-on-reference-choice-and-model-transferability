# ======================================================================
# STEP 03 — RAW RA + PAIRWISE BALANCED BRAY SIMILARITY
# ======================================================================
# Expensive biological quantities are computed ONCE.
# No environmental/geographic weighting. No normalization.
# ======================================================================
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))

required <- c("dplyr","tidyr","readr","tibble","betapart","future","future.apply")
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Install: ",paste(missing,collapse=", "))
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
  library(betapart); library(future); library(future.apply)
})

STEP01 <- file.path(DIRS$step01,"data")
DATA_DIR <- file.path(DIRS$step03,"data")
CACHE_DIR <- file.path(DIRS$step03,"cache")
dir.create(DATA_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(CACHE_DIR,recursive=TRUE,showWarnings=FALSE)

pr <- read_csv(file.path(STEP01,"predicts_analysis_records.csv"),
               show_col_types=FALSE)
membership <- readRDS(file.path(STEP01,"reference_site_membership_long.rds"))

# RA -------------------------------------------------------------------
abundance <- pr |>
  filter(Diversity_metric_type=="Abundance") |>
  group_by(site_id) |>
  summarise(
    study_id=first_non_missing(study_id),
    TotalAbundance=sum(Effort_corrected_measurement,na.rm=TRUE),
    .groups="drop"
  ) |>
  group_by(study_id) |>
  mutate(
    MaxAbundance=max(TotalAbundance,na.rm=TRUE),
    RA_raw=safe_divide(TotalAbundance,MaxAbundance)
  ) |>
  ungroup()

saveRDS(abundance,file.path(CACHE_DIR,"rescaled_abundance_once.rds"))
write_csv_safe(abundance,file.path(DATA_DIR,"01_rescaled_abundance_once.csv"))

# Assemblage -----------------------------------------------------------
req <- c("Diversity_metric_type","Sampling_effort",
         "Taxon_name_entered","Measurement")
miss <- setdiff(req,names(pr))
if(length(miss)) stop("Missing PREDICTS assemblage columns: ",
                      paste(miss,collapse=", "))

a <- pr |>
  filter(
    Diversity_metric_type=="Abundance",
    !is.na(site_id),!is.na(study_id),!is.na(Taxon_name_entered)
  )

quality <- a |>
  group_by(study_id) |>
  summarise(
    n_sites=n_distinct(site_id),
    n_sampling_effort=n_distinct(Sampling_effort),
    n_species=n_distinct(Taxon_name_entered),
    eligible=n_sites>=2L & n_sampling_effort==1L & n_species>1L,
    .groups="drop"
  )
write_csv_safe(quality,file.path(DATA_DIR,"02_study_assemblage_quality.csv"))

eligible_st <- quality |> filter(eligible) |> pull(study_id)

# Retain only eligible studies, then split into study-specific objects
a_eligible <- a |>
  dplyr::filter(study_id %in% eligible_st)

study_data <- split(
  a_eligible,
  a_eligible$study_id,
  drop = TRUE
)

rm(a_eligible, a, pr, membership)
gc()

# IMPORTANT: calc_study now receives the data, not the study ID
calc_study <- function(d) {
  
  study_id_current <- unique(d$study_id)
  
  if (length(study_id_current) != 1L) {
    stop("calc_study received records from more than one study")
  }
  
  wide <- d |>
    dplyr::select(
      site_id,
      Taxon_name_entered,
      Measurement
    ) |>
    dplyr::filter(
      !is.na(site_id),
      !is.na(Taxon_name_entered),
      !is.na(Measurement)
    ) |>
    dplyr::group_by(
      site_id,
      Taxon_name_entered
    ) |>
    dplyr::summarise(
      Measurement = sum(Measurement, na.rm = TRUE),
      .groups = "drop"
    ) |>
    tidyr::pivot_wider(
      names_from = Taxon_name_entered,
      values_from = Measurement,
      values_fill = 0
    )
  
  site_ids <- as.character(wide$site_id)
  
  if (length(site_ids) < 2L) {
    return(tibble::tibble())
  }
  
  mat <- as.matrix(
    wide[, setdiff(names(wide), "site_id"), drop = FALSE]
  )
  
  storage.mode(mat) <- "double"
  mat[!is.finite(mat)] <- 0
  
  if (ncol(mat) < 2L) {
    return(tibble::tibble())
  }
  
  cmb <- utils::combn(
    seq_along(site_ids),
    2L
  )
  
  bray_similarity <- vapply(
    seq_len(ncol(cmb)),
    function(k) {
      
      i <- cmb[1L, k]
      j <- cmb[2L, k]
      
      pair_mat <- mat[c(i, j), , drop = FALSE]
      totals <- rowSums(pair_mat, na.rm = TRUE)
      
      if (all(totals == 0)) {
        return(NA_real_)
      }
      
      if (any(totals == 0)) {
        return(0)
      }
      
      tryCatch(
        1 - betapart::bray.part(pair_mat)$bray.bal,
        error = function(e) NA_real_
      )
    },
    numeric(1)
  )
  
  tibble::tibble(
    study_id = study_id_current,
    site_a   = site_ids[cmb[1L, ]],
    site_b   = site_ids[cmb[2L, ]],
    Cs_pair  = bray_similarity
  )
}


workers <- min(4L, length(study_data))

future::plan(
  future::multisession,
  workers = workers
)

pairwise <- dplyr::bind_rows(
  future.apply::future_lapply(
    study_data,
    calc_study,
    future.seed = TRUE,
    future.packages = c(
      "dplyr",
      "tidyr",
      "tibble",
      "betapart"
    ),
    future.globals = FALSE,
    future.scheduling = 1
  )
)

future::plan(future::sequential)

# Fail immediately if the pairwise calculation did not produce usable Cs.
if (nrow(pairwise) == 0L) {
  stop("Pairwise calculation returned zero rows")
}

if (!"Cs_pair" %in% names(pairwise)) {
  stop(
    "Cs_pair column missing. Columns found: ",
    paste(names(pairwise), collapse = ", ")
  )
}

finite_cs <- pairwise$Cs_pair[is.finite(pairwise$Cs_pair)]

if (length(finite_cs) == 0L) {
  stop("Pairwise calculation returned no finite Cs values")
}

if (any(finite_cs < 0 | finite_cs > 1)) {
  stop("Cs_pair contains values outside [0,1]")
}

saveRDS(pairwise,file.path(CACHE_DIR,"pairwise_balanced_bray_similarity.rds"))
write_csv_safe(pairwise,file.path(DATA_DIR,"03_pairwise_balanced_bray_similarity.csv"))

# Sanity
sanity <- tibble(
  quantity=c("RA_min","RA_max","Cs_pair_min","Cs_pair_max"),
  value=c(min(abundance$RA_raw,na.rm=TRUE),max(abundance$RA_raw,na.rm=TRUE),
          min(finite_cs),max(finite_cs))
)
write_csv_safe(sanity,file.path(DATA_DIR,"04_raw_component_sanity.csv"))
