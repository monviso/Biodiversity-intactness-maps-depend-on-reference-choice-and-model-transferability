# STEP 11 — main and supplementary paper tables
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(readr)})
OUT <- file.path(DIRS$step10,"tables");dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
perf <- read_csv(file.path(DIRS$step07,"baseline_model_performance.csv"),show_col_types=FALSE)
write_csv_safe(perf |> select(response,target_id,model_config,status,n_train,n_studies,AIC,BIC,logLik,
                              R2_marginal,R2_conditional,fixed_explained_variance,ICC,RMSE_train,MAE_train,singular,converged),
               file.path(OUT,"Table1_model_performance.csv"))

bio <- read_csv(file.path(DIRS$step08,"biome_sensitivity_coefficients.csv"),show_col_types=FALSE) |> mutate(sensitivity_domain="Biome")
king <- read_csv(file.path(DIRS$step09,"kingdom_sensitivity_coefficients.csv"),show_col_types=FALSE) |> mutate(sensitivity_domain="Kingdom")
sens <- bind_rows(bio,king) |> select(sensitivity_domain,response,target_id,model_config,sensitivity,group,
                                      term,estimate,conf.low,conf.high,p.value,significant)
write_csv_safe(sens,file.path(OUT,"TableS_full_sensitivity_coefficients.csv"))

base <- read_csv(file.path(DIRS$step07,"baseline_coefficients.csv"),show_col_types=FALSE) |>
  select(response,target_id,model_config,term,base_estimate=estimate,base_p=p.value)
summary <- sens |> left_join(base,by=c("response","target_id","model_config","term")) |>
  mutate(sign_change=is.finite(estimate)&is.finite(base_estimate)&sign(estimate)!=sign(base_estimate),
         lost_significance=!is.na(base_p)&base_p<.05&(!is.na(p.value)&p.value>=.05)) |>
  filter(sign_change|lost_significance) |> group_by(sensitivity_domain,response,target_id,model_config,sensitivity,group) |>
  summarise(sign_changed=paste(term[sign_change],collapse="; "),
            lost_significance=paste(term[lost_significance],collapse="; "),.groups="drop")
write_csv_safe(summary,file.path(OUT,"Table2_compact_sensitivity_changes.csv"))

for(domain in c("biome","kingdom")) {
  m <- read_csv(file.path(if(domain=="biome") DIRS$step08 else DIRS$step09,
                          paste0(domain,"_sensitivity_metrics.csv")),show_col_types=FALSE)
  write_csv_safe(m,file.path(OUT,paste0("TableS_",domain,"_transfer_performance.csv")))
}

