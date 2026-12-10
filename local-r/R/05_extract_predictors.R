# ======================================================================
# STEP 05 — EXTRACT SITE PREDICTORS ONCE
# HHLU proportions + GLAD/GLCLU + WorldPop
# ======================================================================
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))


required <- c("dplyr","tidyr","readr","tibble","sf","terra","exactextractr",
              "future","future.apply")
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Install: ",paste(missing,collapse=", "))
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
  library(sf); library(terra); library(exactextractr)
  library(future); library(future.apply)
})

SITE_FILE <- file.path(DIRS$step01,"data","site_base_table.csv")
DATA_DIR <- file.path(DIRS$step05,"data")
CACHE_DIR <- file.path(DIRS$step05,"cache")
dir.create(DATA_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(CACHE_DIR,recursive=TRUE,showWarnings=FALSE)

sites <- read_csv(SITE_FILE,show_col_types=FALSE) |>
  mutate(observation_year=as.integer(observation_year))

# Resolve a raster root from 00_config.R when available, with a local fallback.
resolve_raster_root <- function(variable_names, fallback_paths, label) {
  configured <- unlist(lapply(variable_names, function(nm) {
    if (exists(nm, inherits=TRUE)) get(nm, inherits=TRUE) else NULL
  }), use.names=FALSE)
  
  candidates <- unique(c(as.character(configured), fallback_paths))
  candidates <- candidates[!is.na(candidates) & nzchar(candidates)]
  existing <- candidates[dir.exists(candidates)]
  
  if (!length(existing)) {
    stop(
      "Cannot find ", label, " root. Checked: ",
      paste(candidates, collapse=", ")
    )
  }
  
  normalizePath(existing[[1]], winslash="/", mustWork=TRUE)
}

WORLDPOP_TILE_ROOT <- resolve_raster_root(
  c("WORLDPOP_ROOT", "WORLDPOP_DIR", "WORLDPOP_RASTER_ROOT"),
  character(),
  "WorldPop"
)

GLCLU_TILE_ROOT <- resolve_raster_root(
  c("GLCLU_ROOT", "GLCLU_DIR", "GLAD_ROOT", "GLAD_DIR"),
  character(),
  "GLCLU/GLAD"
)

# GLCLU is available only at five-year epochs, not annually.
GLCLU_AVAILABLE_YEARS <- c(2000L,2005L,2010L,2015L,2020L)

closest_glclu_year <- function(observation_year) {
  observation_year <- as.integer(observation_year)
  GLCLU_AVAILABLE_YEARS[
    which.min(abs(GLCLU_AVAILABLE_YEARS-observation_year))
  ]
}

discover_worldpop_tiles <- function(year) {
  year <- as.integer(year)
  year_dir <- file.path(WORLDPOP_TILE_ROOT,as.character(year))
  search_root <- if (dir.exists(year_dir)) year_dir else WORLDPOP_TILE_ROOT
  
  files <- list.files(
    search_root,
    pattern=paste0("^worldpop_density_",year,"_.*\\.tif$"),
    full.names=TRUE,
    recursive=TRUE,
    ignore.case=TRUE
  )
  
  if (!length(files)) {
    stop("No WorldPop tiles found for ",year," under ",search_root)
  }
  
  sort(unique(normalizePath(files,winslash="/",mustWork=TRUE)))
}

discover_glclu_tiles <- function(year) {
  year <- as.integer(year)
  
  files <- list.files(
    GLCLU_TILE_ROOT,
    pattern=paste0("^",year,"_.*\\.tif$"),
    full.names=TRUE,
    recursive=TRUE,
    ignore.case=TRUE
  )
  
  if (!length(files)) {
    stop("No GLCLU/GLAD tiles found for ",year," under ",GLCLU_TILE_ROOT)
  }
  
  sort(unique(normalizePath(files,winslash="/",mustWork=TRUE)))
}

# Create a lightweight annual virtual mosaic. No full mosaic is written.
# Return a filename so no SpatRaster object is exported to parallel workers.
annual_vrt_path <- function(files,label,year) {
  if (!length(files)) stop("No files supplied for ",label," ",year)
  if (length(files)==1L) return(files[[1]])
  
  vrt_file <- file.path(
    CACHE_DIR,
    paste0(tolower(label),"_",as.integer(year),".vrt")
  )
  
  if (!file.exists(vrt_file)) {
    message("[VRT] Building ",label," ",year," from ",length(files)," tiles")
    x <- terra::vrt(files,filename=vrt_file,overwrite=TRUE)
    rm(x)
    gc(verbose=FALSE)
  }
  
  normalizePath(vrt_file,winslash="/",mustWork=TRUE)
}

# Limit the virtual raster view to this year's sites plus extraction buffer.
crop_to_sites <- function(r,site_sf,buffer_m) {
  footprint <- if (buffer_m>0) st_buffer(site_sf,dist=buffer_m) else site_sf
  terra::crop(r,terra::ext(terra::vect(footprint)),snap="out")
}

extract_from_sites <- function(r,site_sf,buffer_m) {
  if(buffer_m<=0) {
    return(as.numeric(terra::extract(r,terra::vect(site_sf))[,2]))
  }
  b <- st_buffer(site_sf,dist=buffer_m)
  exactextractr::exact_extract(r,b,"mean",progress=FALSE)
}

years <- sort(unique(sites$observation_year))

# One validated checkpoint per observation year. A completed year is reused on
# restart; an absent, unreadable or mismatched checkpoint is recalculated.
YEAR_CACHE_DIR <- file.path(CACHE_DIR,"yearly_predictors")
dir.create(YEAR_CACHE_DIR,recursive=TRUE,showWarnings=FALSE)

year_checkpoint_path <- function(year) {
  file.path(YEAR_CACHE_DIR,paste0("site_predictors_",as.integer(year),".rds"))
}

checkpoint_is_valid <- function(sy) {
  y <- unique(sy$observation_year)
  if (length(y)!=1L) return(FALSE)
  
  checkpoint <- year_checkpoint_path(y)
  if (!file.exists(checkpoint)) return(FALSE)
  
  x <- tryCatch(readRDS(checkpoint),error=function(e) NULL)
  if (is.null(x) || !is.data.frame(x)) return(FALSE)
  
  required_columns <- c(
    "site_id","study_id","latitude","longitude","observation_year",
    paste0("HHLU_",HHLU_FRACTION_CLASSES),
    "WORLDPOP_raw","GLAD_class"
  )
  
  if (!all(required_columns %in% names(x))) return(FALSE)
  if (nrow(x)!=nrow(sy)) return(FALSE)
  if (!identical(
    sort(as.character(x$site_id)),
    sort(as.character(sy$site_id))
  )) return(FALSE)
  if (!all(as.integer(x$observation_year)==as.integer(y))) return(FALSE)
  
  TRUE
}

# Each job contains only one observation year's sites, avoiding export of the
# complete site table to every multisession worker.
site_jobs <- split(sites,sites$observation_year,drop=TRUE)
checkpoint_ok <- vapply(site_jobs,checkpoint_is_valid,logical(1))
pending_jobs <- site_jobs[!checkpoint_ok]
pending_years <- as.integer(names(pending_jobs))

if (any(checkpoint_ok)) {
  message(
    "[RESUME] Reusing ",sum(checkpoint_ok)," completed years: ",
    paste(names(site_jobs)[checkpoint_ok],collapse=", ")
  )
}
message("[RESUME] Years still requiring extraction: ",length(pending_jobs))

# Build/reuse VRTs once, sequentially. This prevents parallel workers from
# simultaneously writing the same GLCLU five-year VRT.
worldpop_vrts <- setNames(
  vapply(pending_years,function(y) {
    annual_vrt_path(discover_worldpop_tiles(y),"worldpop",y)
  },character(1)),
  as.character(pending_years)
)

glclu_epochs <- sort(unique(vapply(
  pending_years,closest_glclu_year,integer(1)
)))
glclu_vrts <- setNames(
  vapply(glclu_epochs,function(y) {
    annual_vrt_path(discover_glclu_tiles(y),"glclu",y)
  },character(1)),
  as.character(glclu_epochs)
)

process_year <- function(sy) {
  y <- unique(sy$observation_year)
  if (length(y)!=1L) stop("A predictor job contains more than one year")
  y <- as.integer(y)
  
  message("[PREDICTORS] ",y)
  py <- sf::st_as_sf(
    sy,coords=c("longitude","latitude"),crs=4326,remove=FALSE
  )
  
  z <- sy |> select(site_id,study_id,latitude,longitude,observation_year,
                    biome,ecoregion,Kingdom,Phylum,taxon_class)
  
  for(cl in HHLU_FRACTION_CLASSES) {
    r <- rast(discover_hhlu_fraction_file(cl,y))
    r <- crop_to_sites(r,py,HHLU_FRACTION_EXTRACTION_BUFFER_M)
    z[[paste0("HHLU_",cl)]] <- extract_from_sites(
      r,py,HHLU_FRACTION_EXTRACTION_BUFFER_M
    )
  }
  
  wr <- terra::rast(worldpop_vrts[[as.character(y)]])
  wr <- crop_to_sites(wr,py,WORLDPOP_EXTRACTION_BUFFER_M)
  z$WORLDPOP_raw <- extract_from_sites(wr,py,WORLDPOP_EXTRACTION_BUFFER_M)
  
  glclu_year <- closest_glclu_year(y)
  message(
    "  GLCLU epoch: ",glclu_year,
    " (closest to observation year ",y,")"
  )
  gr <- terra::rast(glclu_vrts[[as.character(glclu_year)]])
  gr <- crop_to_sites(gr,py,GLAD_EXTRACTION_BUFFER_M)
  z$GLAD_class <- as.integer(
    extract_from_sites(gr,py,GLAD_EXTRACTION_BUFFER_M)
  )
  
  rm(list=intersect(c("r","wr","gr"),ls()))
  gc(verbose=FALSE)
  
  # Write atomically: an interrupted write never becomes a valid checkpoint.
  checkpoint <- year_checkpoint_path(y)
  temporary <- paste0(checkpoint,".",Sys.getpid(),".tmp")
  saveRDS(z,temporary)
  if (file.exists(checkpoint)) unlink(checkpoint)
  if (!file.rename(temporary,checkpoint)) {
    unlink(temporary)
    stop("Could not finalize yearly checkpoint: ",checkpoint)
  }
  message("[CHECKPOINT] Completed ",y)
  
  z
}

# Four workers is a practical default for raster I/O on a local drive. More
# workers can be requested through BII_PREDICTOR_WORKERS, but may saturate disk.
requested_workers <- suppressWarnings(as.integer(
  Sys.getenv("BII_PREDICTOR_WORKERS",unset="4")
))
if (!is.finite(requested_workers) || requested_workers<1L) requested_workers <- 4L
workers <- min(
  requested_workers,
  max(1L,length(pending_jobs)),
  max(1L,parallel::detectCores(logical=TRUE)-1L)
)

# Load completed checkpoints first, then fill only the missing years.
out <- setNames(vector("list",length(site_jobs)),names(site_jobs))
if (any(checkpoint_ok)) {
  out[checkpoint_ok] <- lapply(
    names(site_jobs)[checkpoint_ok],
    function(y) readRDS(year_checkpoint_path(y))
  )
}

if (length(pending_jobs)) {
  message(
    "[PARALLEL] Processing ",length(pending_jobs),
    " remaining years with ",workers," workers"
  )
  future::plan(future::multisession,workers=workers)
  
  new_out <- tryCatch(
    future.apply::future_lapply(
      pending_jobs,
      process_year,
      future.seed=TRUE,
      future.packages=c("dplyr","sf","terra","exactextractr"),
      future.scheduling=Inf
    ),
    finally=future::plan(future::sequential)
  )
  
  out[names(new_out)] <- new_out
} else {
  message("[RESUME] All years already completed; no raster extraction needed")
}

pred <- bind_rows(out) |>
  mutate(
    WORLDPOP_model=case_when(
      WORLDPOP_TRANSFORM=="log1p" ~ log1p(pmax(0,WORLDPOP_raw)),
      TRUE ~ WORLDPOP_raw
    ),
    HHLU_sum=rowSums(across(all_of(paste0("HHLU_",HHLU_FRACTION_CLASSES))),
                     na.rm=FALSE)
  )

# Global WorldPop scaling constants fixed for every later subset.
wp_mean <- mean(pred$WORLDPOP_model,na.rm=TRUE)
wp_sd <- sd(pred$WORLDPOP_model,na.rm=TRUE)
pred$WORLDPOP_z <- if(SCALE_WORLDPOP)
  (pred$WORLDPOP_model-wp_mean)/wp_sd else pred$WORLDPOP_model

# GLAD factor levels/reference fixed globally.
glad_tab <- sort(table(pred$GLAD_class),decreasing=TRUE)
glad_reference <- if(length(glad_tab)) as.integer(names(glad_tab)[1]) else NA_integer_

metadata <- list(
  worldpop_transform=WORLDPOP_TRANSFORM,
  worldpop_mean=wp_mean,
  worldpop_sd=wp_sd,
  glad_reference_class=glad_reference,
  hhlu_reference_fraction=HHLU_REFERENCE_FRACTION
)
saveRDS(metadata,file.path(DATA_DIR,"predictor_scaling_metadata.rds"))

write_csv_safe(pred,file.path(DATA_DIR,"site_predictors.csv"))

audit <- tibble(
  metric=c("n_sites","HHLU_sum_mean","HHLU_sum_min","HHLU_sum_max",
           "WorldPop_mean","WorldPop_sd","GLAD_reference"),
  value=c(nrow(pred),mean(pred$HHLU_sum,na.rm=TRUE),
          min(pred$HHLU_sum,na.rm=TRUE),max(pred$HHLU_sum,na.rm=TRUE),
          wp_mean,wp_sd,glad_reference)
)
write_csv_safe(audit,file.path(DATA_DIR,"predictor_integrity_summary.csv"))
