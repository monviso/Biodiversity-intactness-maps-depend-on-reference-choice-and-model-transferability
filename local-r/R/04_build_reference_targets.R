# ======================================================================
# STEP 04 — BUILD 13 RAW REFERENCE-POOL TARGETS
# ======================================================================
# PREDICTS + 6 SCENARIO_ONLY + 6 INTERSECTION.
# UNWEIGHTED Cs only. No UNION. No normalization.
# ======================================================================
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
})

MFILE <- file.path(DIRS$step01,"data","reference_site_membership_long.rds")
PAIRFILE <- file.path(DIRS$step03,"cache","pairwise_balanced_bray_similarity.rds")
RAFILE <- file.path(DIRS$step03,"cache","rescaled_abundance_once.rds")
DATA_DIR <- file.path(DIRS$step04,"data")
CACHE_DIR <- file.path(DIRS$step04,"cache")
dir.create(DATA_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(CACHE_DIR,recursive=TRUE,showWarnings=FALSE)

m <- readRDS(MFILE)
pairwise <- readRDS(PAIRFILE)
ra <- readRDS(RAFILE)

base_meta <- m |> filter(scenario_id=="PREDICTS") |>
  distinct(site_id,study_id,.keep_all=TRUE) |>
  select(site_id,study_id,latitude,longitude,observation_year,biome,ecoregion,
         Kingdom,Phylum,taxon_class,Predominant_land_use,Use_intensity,
         predicts_primary)

pred_refs <- m |> filter(scenario_id=="PREDICTS",available,primary) |>
  distinct(study_id,site_id)

rs_defs <- m |> filter(scenario_id!="PREDICTS") |>
  distinct(scenario_id,product,buffer_km,threshold,forward_years) |>
  arrange(buffer_km,threshold,forward_years)

defs <- list(tibble(
  target_id="PREDICTS",source_scenario_id="PREDICTS",pool_type="PREDICTS",
  product="PREDICTS",buffer_km=NA_real_,threshold=NA_real_,forward_years=NA_integer_
))
refs <- list(pred_refs |> mutate(
  target_id="PREDICTS",source_scenario_id="PREDICTS",pool_type="PREDICTS"
))

for(i in seq_len(nrow(rs_defs))) {
  s <- rs_defs[i,]
  sr <- m |> filter(scenario_id==s$scenario_id[[1]],available,primary) |>
    distinct(study_id,site_id)
  pools <- list(
    SCENARIO_ONLY=sr,
    INTERSECTION=inner_join(pred_refs,sr,by=c("study_id","site_id"))
  )
  for(pt in names(pools)) {
    tid <- paste0(s$scenario_id[[1]],"__",pt)
    defs[[length(defs)+1L]] <- tibble(
      target_id=tid,source_scenario_id=s$scenario_id[[1]],pool_type=pt,
      product="HHLU",buffer_km=s$buffer_km[[1]],threshold=s$threshold[[1]],
      forward_years=s$forward_years[[1]]
    )
    refs[[length(refs)+1L]] <- pools[[pt]] |>
      mutate(target_id=tid,source_scenario_id=s$scenario_id[[1]],pool_type=pt)
  }
}
target_defs <- bind_rows(defs)
ref_membership <- bind_rows(refs)
write_csv_safe(target_defs,file.path(DATA_DIR,"01_target_definitions.csv"))
write_csv_safe(ref_membership,file.path(DATA_DIR,"02_reference_membership.csv"))

# Directed pair cache + self-comparisons.
directed <- bind_rows(
  pairwise |> transmute(study_id,focal_site_id=site_b,
                        reference_site_id=site_a,Cs_pair),
  pairwise |> transmute(study_id,focal_site_id=site_a,
                        reference_site_id=site_b,Cs_pair)
)
all_sites <- bind_rows(
  pairwise |> transmute(study_id,site_id=site_a),
  pairwise |> transmute(study_id,site_id=site_b)
) |> distinct()
self <- all_sites |> transmute(
  study_id,focal_site_id=site_id,reference_site_id=site_id,Cs_pair=1
)
directed <- bind_rows(directed,self)

calc_target <- function(tid) {
  rr <- ref_membership |> filter(target_id==tid) |> distinct(study_id,site_id)
  valid <- rr |> count(study_id,name="n_ref") |> filter(n_ref>=MIN_REFERENCE_SITES)
  rr <- rr |> semi_join(valid,by="study_id") |> rename(reference_site_id=site_id)
  if(!nrow(rr)) return(tibble())
  directed |>
    inner_join(rr,by=c("study_id","reference_site_id")) |>
    group_by(study_id,focal_site_id) |>
    summarise(Cs_unweighted_raw=safe_mean(Cs_pair),
              n_refs=sum(is.finite(Cs_pair)),.groups="drop") |>
    rename(site_id=focal_site_id) |>
    mutate(target_id=tid)
}

raw <- bind_rows(lapply(target_defs$target_id,calc_target))

targets <- raw |>
  left_join(ra |> select(site_id,RA_raw,TotalAbundance,MaxAbundance),by="site_id") |>
  left_join(base_meta |> select(-study_id),by="site_id") |>
  left_join(target_defs,by="target_id") |>
  mutate(
    BII_unweighted_raw=RA_raw*Cs_unweighted_raw,
    Cs_primary_raw=Cs_unweighted_raw,
    BII_primary_raw=BII_unweighted_raw,
    target_label=ifelse(target_id=="PREDICTS","PREDICTS",
                        paste(source_scenario_id,pool_type,sep=" | "))
  )

saveRDS(targets,file.path(CACHE_DIR,"all_reference_targets_raw.rds"))
write_csv_safe(targets,file.path(DATA_DIR,"bii_PRIMARY_reference_pools_raw.csv"))

support <- targets |>
  group_by(target_id,target_label,source_scenario_id,pool_type) |>
  summarise(
    n_obs=n_distinct(site_id),n_studies=n_distinct(study_id),
    n_biomes=n_distinct(biome),n_kingdoms=n_distinct(Kingdom),
    mean_RA=safe_mean(RA_raw),mean_Cs=safe_mean(Cs_unweighted_raw),
    mean_BII=safe_mean(BII_unweighted_raw),.groups="drop"
  )
write_csv_safe(support,file.path(DATA_DIR,"03_target_support.csv"))
