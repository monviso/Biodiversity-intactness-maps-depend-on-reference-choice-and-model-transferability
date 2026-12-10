# STEP 07 ??? baseline models
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))
source(file.path("R", "07_model_functions.R"))
suppressPackageStartupMessages({library(dplyr);library(readr)})
dir.create(DIRS$step07,recursive=TRUE,showWarnings=FALSE)
targets <- read_csv(file.path(DIRS$step04,"data","bii_PRIMARY_reference_pools_raw.csv"),show_col_types=FALSE)
pred <- read_csv(file.path(DIRS$step05,"data","site_predictors.csv"),show_col_types=FALSE) |>
  filter(between(as.integer(observation_year),2001L,2020L))
targets <- targets |> semi_join(pred,by=c("site_id","study_id"))
ra <- targets |> select(site_id,study_id,RA_raw) |> distinct() |> inner_join(pred,by=c("site_id","study_id"))
cs <- targets |> inner_join(pred,by=c("site_id","study_id"),suffix=c("","_pred"))
res <- run_configs(ra,NULL,"RA_raw","RA","RA_INVARIANT")
for(tid in unique(cs$target_id)) res <- c(res,run_configs(filter(cs,target_id==tid),NULL,
                                                          "Cs_unweighted_raw","Cs",tid))
write_csv_safe(bind_rows(lapply(res,`[[`,"coefficients")),file.path(DIRS$step07,"baseline_coefficients.csv"))
write_csv_safe(bind_rows(lapply(res,`[[`,"metrics")),file.path(DIRS$step07,"baseline_model_performance.csv"))
write_csv_safe(bind_rows(lapply(res,`[[`,"status")),file.path(DIRS$step07,"baseline_model_status.csv"))
saveRDS(lapply(res,`[[`,"model"),file.path(DIRS$step07,"baseline_models.rds"))
