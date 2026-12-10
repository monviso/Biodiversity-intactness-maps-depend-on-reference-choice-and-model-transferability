# STEP 05 — reuse HHLU/WorldPop and add HII, 2001–2020
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(sf); library(terra)
  library(exactextractr); library(future); library(future.apply)
})

YEAR_MIN <- 2001L; YEAR_MAX <- 2020L
HII_ROOT <- get("HII_ROOT", inherits = TRUE)
HII_BUFFER_M <- if(exists("HII_EXTRACTION_BUFFER_M")) HII_EXTRACTION_BUFFER_M else 5000
DATA_DIR <- file.path(DIRS$step05,"data")
CACHE_DIR <- file.path(DIRS$step05,"cache")
OLD_CACHE <- file.path(CACHE_DIR,"yearly_predictors")
NEW_CACHE <- file.path(CACHE_DIR,"yearly_predictors_hii")
dir.create(DATA_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(NEW_CACHE,recursive=TRUE,showWarnings=FALSE)

sites <- read_csv(file.path(DIRS$step01,"data","site_base_table.csv"),show_col_types=FALSE) |>
  mutate(observation_year=as.integer(observation_year)) |>
  filter(between(observation_year,YEAR_MIN,YEAR_MAX))
stopifnot(nrow(sites)>0, !any(sites$observation_year==2000L))

hii_files <- function(year) {
  root <- file.path(HII_ROOT,sprintf("hii_%04d-01-01",as.integer(year)))
  if (file.exists(root) && !dir.exists(root)) return(normalizePath(root,winslash="/"))
  cand <- c(root,paste0(root,".tif"),paste0(root,".tiff"))
  direct <- cand[file.exists(cand) & !dir.exists(cand)]
  if(length(direct)) return(normalizePath(direct[[1]],winslash="/"))
  if(!dir.exists(root)) stop("Missing HII source for ",year,": ",root)
  fs <- list.files(root,"\\.(tif|tiff)$",full.names=TRUE,recursive=TRUE,ignore.case=TRUE)
  if(!length(fs)) stop("No HII GeoTIFFs in ",root)
  fs <- sort(normalizePath(fs,winslash="/"))
  if(length(fs)==1L) return(fs)
  vrt <- file.path(NEW_CACHE,paste0("hii_",year,".vrt"))
  if(!file.exists(vrt)) { message("[VRT] HII ",year," from ",length(fs)," tiles"); terra::vrt(fs,vrt,overwrite=TRUE) }
  normalizePath(vrt,winslash="/")
}

extract_mean <- function(r,pts,buffer_m) {
  if(buffer_m<=0) return(as.numeric(terra::extract(r,terra::vect(pts))[,2]))
  exactextractr::exact_extract(r,st_buffer(pts,buffer_m),"mean",progress=FALSE)
}

required_base <- c("site_id","study_id","latitude","longitude","observation_year",
                   paste0("HHLU_",HHLU_FRACTION_CLASSES),"WORLDPOP_raw")
new_path <- function(y) file.path(NEW_CACHE,paste0("site_predictors_",y,".rds"))
old_path <- function(y) file.path(OLD_CACHE,paste0("site_predictors_",y,".rds"))
valid <- function(x,sy,need_hii=TRUE) is.data.frame(x) && nrow(x)==nrow(sy) &&
  all(c(required_base,if(need_hii) "HII_raw") %in% names(x)) &&
  setequal(as.character(x$site_id),as.character(sy$site_id))

process_year <- function(sy) {
  y <- unique(sy$observation_year); stopifnot(length(y)==1L)
  np <- new_path(y)
  done <- if(file.exists(np)) tryCatch(readRDS(np),error=function(e) NULL) else NULL
  if(valid(done,sy,TRUE)) return(done)
  
  op <- old_path(y)
  z <- if(file.exists(op)) tryCatch(readRDS(op),error=function(e) NULL) else NULL
  if(!valid(z,sy,FALSE)) stop(
    "No valid existing HHLU/WorldPop checkpoint for ",y,
    ". Run the previous Step 05 for this year first."
  )
  z <- z |> select(-any_of(c("GLAD_class","GLCLU_class","HII_raw","HII_z")))
  pts <- st_as_sf(sy,coords=c("longitude","latitude"),crs=4326,remove=FALSE)
  r <- rast(hii_files(y))
  footprint <- st_buffer(pts,HII_BUFFER_M)
  r <- crop(r,ext(vect(footprint)),snap="out")
  z$HII_raw <- extract_mean(r,pts,HII_BUFFER_M)
  tmp <- paste0(np,".",Sys.getpid(),".tmp"); saveRDS(z,tmp)
  if(file.exists(np)) unlink(np); stopifnot(file.rename(tmp,np))
  message("[CHECKPOINT] HII completed ",y)
  z
}

jobs <- split(sites,sites$observation_year)
workers <- min(as.integer(Sys.getenv("BII_PREDICTOR_WORKERS","4")),length(jobs),
               max(1L,parallel::detectCores()-1L))
plan(multisession,workers=max(1L,workers))
out <- tryCatch(future_lapply(jobs,process_year,future.seed=TRUE,
                              future.packages=c("dplyr","sf","terra","exactextractr")),finally=plan(sequential))
pred <- bind_rows(out) |> filter(between(observation_year,YEAR_MIN,YEAR_MAX))

pred <- pred |> mutate(
  WORLDPOP_model=if(exists("WORLDPOP_TRANSFORM") && WORLDPOP_TRANSFORM=="log1p") log1p(pmax(0,WORLDPOP_raw)) else WORLDPOP_raw,
  HII_z=as.numeric(scale(HII_raw)),
  WORLDPOP_z=as.numeric(scale(WORLDPOP_model)),
  HHLU_sum=rowSums(across(all_of(paste0("HHLU_",HHLU_FRACTION_CLASSES))),na.rm=FALSE)
)
metadata <- list(year_min=YEAR_MIN,year_max=YEAR_MAX,
                 hii_mean=mean(pred$HII_raw,na.rm=TRUE),hii_sd=sd(pred$HII_raw,na.rm=TRUE),
                 worldpop_mean=mean(pred$WORLDPOP_model,na.rm=TRUE),worldpop_sd=sd(pred$WORLDPOP_model,na.rm=TRUE),
                 hhlu_classes=HHLU_FRACTION_CLASSES,hii_buffer_m=HII_BUFFER_M)
saveRDS(metadata,file.path(DATA_DIR,"predictor_scaling_metadata.rds"))
write_csv_safe(pred,file.path(DATA_DIR,"site_predictors.csv"))
write_csv_safe(tibble(metric=c("n_sites","min_year","max_year","HHLU_sum_min","HHLU_sum_max","HII_missing"),
                      value=c(nrow(pred),min(pred$observation_year),max(pred$observation_year),min(pred$HHLU_sum,na.rm=TRUE),
                              max(pred$HHLU_sum,na.rm=TRUE),sum(!is.finite(pred$HII_raw)))),
               file.path(DATA_DIR,"predictor_integrity_summary.csv"))
