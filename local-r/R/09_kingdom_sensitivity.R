# STEP 09 ??? kingdom transfer sensitivity
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))
source(file.path("R", "07_model_functions.R"))
suppressPackageStartupMessages({library(dplyr);library(readr)})
targets <- read_csv(file.path(DIRS$step04,"data","bii_PRIMARY_reference_pools_raw.csv"),show_col_types=FALSE)
pred <- read_csv(file.path(DIRS$step05,"data","site_predictors.csv"),show_col_types=FALSE) |> filter(observation_year>=2001)
targets <- targets |> semi_join(pred,by=c("site_id","study_id"))
ra <- targets |> select(site_id,study_id,RA_raw) |> distinct() |> inner_join(pred,by=c("site_id","study_id"))
cs <- targets |>
  inner_join(pred,by=c("site_id","study_id"),suffix=c("","_pred"))

# Keep one canonical grouping column after the join.  Earlier versions used
# the default .x/.y suffixes, so `Kingdom` disappeared and the Cs loop silently
# generated no sensitivity groups.
if (!"Kingdom" %in% names(cs) && "Kingdom_pred" %in% names(cs)) {
  cs <- cs |> rename(Kingdom=Kingdom_pred)
}
if (!"Kingdom" %in% names(cs)) {
  stop("Cs data contain no `Kingdom` column after joining predictors")
}

message("[Cs KINGDOM] ",n_distinct(cs$target_id)," targets; ",
        n_distinct(cs$Kingdom,na.rm=TRUE)," kingdom groups")
r <- list(run_sensitivity(ra,"RA_raw","RA","RA_INVARIANT","Kingdom"))
for(tid in unique(na.omit(cs$target_id))) {
  message("[Cs KINGDOM] target: ",tid)
  r <- c(r,list(run_sensitivity(
    filter(cs,target_id==tid),"Cs_unweighted_raw","Cs",tid,"Kingdom"
  )))
}
dir.create(DIRS$step09,recursive=TRUE,showWarnings=FALSE)
result_tables <- lapply(c("coefficients","metrics","status","predictions"),function(nm) {
  bind_rows(lapply(r,`[[`,nm)) |> distinct()
})
names(result_tables) <- c("coefficients","metrics","status","predictions")
for(nm in names(result_tables)) write_csv_safe(
  result_tables[[nm]],file.path(DIRS$step09,paste0("kingdom_sensitivity_",nm,".csv"))
)

ranked <- result_tables$metrics |>
  filter(status=="COMPLETED",prediction_status=="COMPLETED") |>
  arrange(response,model_config,sensitivity,target_id,
          desc(R2_test_original),desc(cor_test_original),MAE_test_original) |>
  group_by(response,model_config,sensitivity,target_id) |>
  mutate(rank_within_target=row_number()) |>
  ungroup()
write_csv_safe(ranked,file.path(DIRS$step09,"kingdom_transfer_ranked_by_target.csv"))
