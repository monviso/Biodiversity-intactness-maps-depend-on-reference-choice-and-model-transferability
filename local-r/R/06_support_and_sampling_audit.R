# STEP 06 ??? model support plus primary-site scenario overlap
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(readr);library(tibble)})
OUT <- file.path(DIRS$step06,"data"); dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
pred <- read_csv(file.path(DIRS$step05,"data","site_predictors.csv"),show_col_types=FALSE) |>
  filter(between(as.integer(observation_year),2001L,2020L))
targets <- read_csv(file.path(DIRS$step04,"data","bii_PRIMARY_reference_pools_raw.csv"),show_col_types=FALSE) |>
  semi_join(pred,by=c("site_id","study_id"))
d <- targets |> inner_join(pred,by=c("site_id","study_id"),suffix=c("","_pred"))

support <- bind_rows(lapply(c(biome="biome",kingdom="Kingdom"),function(v) d |>
                              filter(!is.na(.data[[v]])) |> group_by(target_id,response_group=.data[[v]]) |>
                              summarise(n_obs=n_distinct(site_id),n_studies=n_distinct(study_id),.groups="drop") |>
                              mutate(grouping_level=ifelse(v=="biome","biome","kingdom"),
                                     eligible=n_obs>=(if(exists("MIN_OBS_MODEL")) MIN_OBS_MODEL else 50) &
                                       n_studies>=(if(exists("MIN_STUDIES_MODEL")) MIN_STUDIES_MODEL else 5))))
write_csv_safe(support,file.path(OUT,"model_support_by_target_group.csv"))

# The long membership object must contain one row/site/scenario. Column names
# from earlier workflow variants are standardized below.
m <- readRDS(file.path(DIRS$step01,"data","reference_site_membership_long.rds")) |> as_tibble() |>
  semi_join(pred,by=c("site_id","study_id"))
pick <- function(candidates,label) { z <- intersect(candidates,names(m)); if(!length(z)) stop("Membership table lacks ",label); z[[1]] }
scenario_col <- pick(c("target_id","scenario_id","reference_definition","definition_id"),"scenario column")
ref_col <- pick(c("primary","reference_eligible","is_primary_minimal","eligible_reference"),"reference flag")
m <- m |> mutate(scenario=as.character(.data[[scenario_col]]),is_ref=as.logical(.data[[ref_col]]))
if(!"PREDICTS" %in% m$scenario) stop("Membership table must include a PREDICTS scenario")

counts <- m |> group_by(scenario) |> summarise(n_studies=n_distinct(study_id),
                                               n_primary_minimal_sites=n_distinct(site_id[is_ref %in% TRUE]),.groups="drop")
pred_ref <- m |> filter(scenario=="PREDICTS",is_ref) |> distinct(study_id,site_id)
scenarios <- setdiff(unique(m$scenario),"PREDICTS")
overlap <- bind_rows(lapply(scenarios,function(sc) {
  sr <- m |> filter(scenario==sc,is_ref) |> distinct(study_id,site_id) |> mutate(scenario_ref=TRUE)
  pred_ref |> left_join(sr,by=c("study_id","site_id")) |> group_by(study_id) |>
    summarise(n_predicts=n(),n_shared=sum(scenario_ref %in% TRUE),
              overlap_pct=100*n_shared/n_predicts,.groups="drop") |> mutate(scenario=sc,.before=1)
}))
write_csv_safe(counts,file.path(OUT,"scenario_study_reference_counts.csv"))
write_csv_safe(overlap,file.path(OUT,"scenario_primary_overlap_by_study.csv"))
