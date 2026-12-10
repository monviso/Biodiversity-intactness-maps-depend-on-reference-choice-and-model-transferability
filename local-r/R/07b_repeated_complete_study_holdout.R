# ======================================================================
# STEP 07B — REPEATED COMPLETE-STUDY HOLDOUT VALIDATION
# Randomly holds out complete studies containing 20–25% of site observations.
# The number of held-out studies is recorded but is not used as an eligibility
# threshold. Splits are identical across RA, all Cs targets and configurations.
# ======================================================================
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))
source(file.path("R", "07_model_functions.R"))

required <- c("dplyr","tidyr","readr","tibble","ggplot2","scales")
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Install: ",paste(missing,collapse=", "))
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
  library(ggplot2); library(scales)
})

# ---------------- User settings ---------------------------------------
N_REPEATS <- 100L
BASE_SEED <- 42L
TEST_FRACTION_MIN <- 0.20
TEST_FRACTION_TARGET <- 0.225
TEST_FRACTION_MAX <- 0.25
MIN_TEST_OBS_RANDOM <- 20L
MAX_SPLIT_ATTEMPTS <- 5000L
SAVE_HOLDOUT_PREDICTIONS <- FALSE

# No minimum number of held-out studies. Override the shared transfer-test
# threshold after sourcing 07_model_functions.R. Training support checks remain.
MIN_TEST_STUDIES <- 1L

OUT_DIR <- file.path(DIRS$step07,"random_study_holdout")
CHECKPOINT_DIR <- file.path(OUT_DIR,"checkpoints")
FIG_DIR <- file.path(OUT_DIR,"figures")
dir.create(OUT_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(CHECKPOINT_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(FIG_DIR,recursive=TRUE,showWarnings=FALSE)
PAPER_DPI <- if(exists("PLOT_DPI")) PLOT_DPI else 400

# ---------------- Assemble analysis data ------------------------------
targets <- read_csv(
  file.path(DIRS$step04,"data","bii_PRIMARY_reference_pools_raw.csv"),
  show_col_types=FALSE
)
pred <- read_csv(
  file.path(DIRS$step05,"data","site_predictors.csv"),
  show_col_types=FALSE
) |>
  mutate(observation_year=as.integer(observation_year)) |>
  filter(between(observation_year,2001L,2020L))
targets <- targets |> semi_join(pred,by=c("site_id","study_id"))

ra <- targets |>
  select(site_id,study_id,RA_raw) |>
  distinct() |>
  inner_join(pred,by=c("site_id","study_id"))
cs <- targets |>
  inner_join(pred,by=c("site_id","study_id"),suffix=c("","_pred"))

# Enforce one common predictor-complete sample across all three configurations,
# making their performance directly comparable within each target and repeat.
all_predictors <- c(paste0("HHLU_",HHLU_FRACTION_CLASSES),"HII_z")
missing_predictors <- setdiff(all_predictors,names(pred))
if(length(missing_predictors)) stop("Missing predictors: ",paste(missing_predictors,collapse=", "))
common_complete <- function(d,response) d |>
  filter(complete.cases(across(all_of(c(response,"study_id",all_predictors)))))
ra <- common_complete(ra,"RA_raw")
cs <- common_complete(cs,"Cs_unweighted_raw")

# Master study weights use distinct sites, not taxonomic records. These weights
# determine the requested 20–25% observation holdout fraction.
master_sites <- bind_rows(
  ra |> select(site_id,study_id),
  cs |> select(site_id,study_id)
) |> distinct()
study_counts <- master_sites |>
  count(study_id,name="n_site_observations") |>
  arrange(study_id)
TOTAL_OBS <- sum(study_counts$n_site_observations)
LOWER_N <- ceiling(TEST_FRACTION_MIN*TOTAL_OBS)
TARGET_N <- round(TEST_FRACTION_TARGET*TOTAL_OBS)
UPPER_N <- floor(TEST_FRACTION_MAX*TOTAL_OBS)

# Dominant biome is retained only for auditing random split composition.
if("biome" %in% names(pred)) {
  study_biome <- pred |>
    filter(!is.na(biome)) |>
    count(study_id,biome,name="n") |>
    group_by(study_id) |>
    slice_max(n,with_ties=FALSE) |>
    ungroup() |>
    select(study_id,dominant_biome=biome)
  study_counts <- study_counts |> left_join(study_biome,by="study_id")
} else study_counts$dominant_biome <- NA_character_

# ---------------- Generate unique constrained splits -----------------
make_one_split <- function(repeat_id,used_signatures) {
  set.seed(BASE_SEED+repeat_id)
  best <- NULL; best_distance <- Inf
  for(attempt in seq_len(MAX_SPLIT_ATTEMPTS)) {
    ord <- sample(seq_len(nrow(study_counts)))
    cum_n <- cumsum(study_counts$n_site_observations[ord])
    eligible <- which(cum_n>=LOWER_N & cum_n<=UPPER_N)
    if(!length(eligible)) next
    k <- eligible[which.min(abs(cum_n[eligible]-TARGET_N))]
    held <- sort(as.character(study_counts$study_id[ord[seq_len(k)]]))
    signature <- paste(held,collapse="||")
    distance <- abs(cum_n[k]-TARGET_N)
    if(signature %in% used_signatures) next
    if(distance<best_distance) {
      best <- list(studies=held,signature=signature,n_test=cum_n[k])
      best_distance <- distance
    }
    if(distance==0) break
  }
  if(is.null(best)) stop("Could not generate split ",repeat_id,
                         " within 20–25%. Consider increasing MAX_SPLIT_ATTEMPTS.")
  best
}

splits <- vector("list",N_REPEATS)
signatures <- character()
for(rr in seq_len(N_REPEATS)) {
  sp <- make_one_split(rr,signatures)
  signatures <- c(signatures,sp$signature)
  splits[[rr]] <- tibble(
    repeat_id=rr,
    study_id=study_counts$study_id,
    partition=ifelse(as.character(study_counts$study_id) %in% sp$studies,"test","train"),
    n_site_observations=study_counts$n_site_observations,
    dominant_biome=study_counts$dominant_biome,
    seed=BASE_SEED+rr,
    total_observations=TOTAL_OBS,
    test_observations=sp$n_test,
    test_fraction=sp$n_test/TOTAL_OBS
  )
}
split_table <- bind_rows(splits)
write_csv_safe(split_table,file.path(OUT_DIR,"random_complete_study_splits.csv"))

split_audit <- split_table |>
  group_by(repeat_id) |>
  summarise(
    seed=first(seed),test_fraction=first(test_fraction),
    n_train_studies=n_distinct(study_id[partition=="train"]),
    n_test_studies=n_distinct(study_id[partition=="test"]),
    n_train_observations=sum(n_site_observations[partition=="train"]),
    n_test_observations=sum(n_site_observations[partition=="test"]),
    n_test_biomes=n_distinct(dominant_biome[partition=="test"],na.rm=TRUE),
    .groups="drop"
  )
write_csv_safe(split_audit,file.path(OUT_DIR,"random_complete_study_split_audit.csv"))

# ---------------- Fit one repeat, with checkpoint ---------------------
checkpoint_path <- function(rr)
  file.path(CHECKPOINT_DIR,sprintf("study_holdout_repeat_%03d.rds",rr))

fit_repeat <- function(rr) {
  cp <- checkpoint_path(rr)
  if(file.exists(cp)) {
    old <- tryCatch(readRDS(cp),error=function(e) NULL)
    if(is.list(old) && all(c("metrics","status","coefficients") %in% names(old))) {
      message("[RESUME] repeat ",rr)
      return(old)
    }
  }
  message("[STUDY HOLDOUT] repeat ",rr,"/",N_REPEATS)
  test_studies <- split_table |>
    filter(repeat_id==rr,partition=="test") |>
    pull(study_id) |>
    as.character()
  
  run_target <- function(d,response_name,response_component,target_id) {
    train <- d |> filter(!as.character(study_id) %in% test_studies)
    test <- d |> filter(as.character(study_id) %in% test_studies)
    z <- run_configs(
      train,test,response_name,response_component,target_id,
      sensitivity="RANDOM_STUDY_HOLDOUT",group_var="repeat_id",group=as.character(rr)
    )
    list(
      coefficients=bind_rows(lapply(z,`[[`,"coefficients")),
      metrics=bind_rows(lapply(z,`[[`,"metrics")),
      status=bind_rows(lapply(z,`[[`,"status")),
      predictions=if(SAVE_HOLDOUT_PREDICTIONS)
        bind_rows(lapply(z,`[[`,"predictions")) else tibble()
    )
  }
  
  ans <- list(run_target(ra,"RA_raw","RA","RA_INVARIANT"))
  for(tid in unique(na.omit(cs$target_id))) {
    ans <- c(ans,list(run_target(
      filter(cs,target_id==tid),"Cs_unweighted_raw","Cs",tid
    )))
  }
  pred_out <- bind_rows(lapply(ans,`[[`,"predictions"))
  if(nrow(pred_out)) pred_out <- pred_out |> mutate(repeat_id=rr)
  out <- list(
    coefficients=bind_rows(lapply(ans,`[[`,"coefficients")) |> mutate(repeat_id=rr),
    metrics=bind_rows(lapply(ans,`[[`,"metrics")) |> mutate(repeat_id=rr),
    status=bind_rows(lapply(ans,`[[`,"status")) |> mutate(repeat_id=rr),
    predictions=pred_out
  )
  tmp <- paste0(cp,".",Sys.getpid(),".tmp"); saveRDS(out,tmp)
  if(file.exists(cp)) unlink(cp); stopifnot(file.rename(tmp,cp))
  out
}

results <- lapply(seq_len(N_REPEATS),fit_repeat)
coefficients <- bind_rows(lapply(results,`[[`,"coefficients")) |> distinct()
metrics <- bind_rows(lapply(results,`[[`,"metrics")) |> distinct()
status <- bind_rows(lapply(results,`[[`,"status")) |> distinct()
predictions <- bind_rows(lapply(results,`[[`,"predictions")) |> distinct()
write_csv_safe(coefficients,file.path(OUT_DIR,"random_study_holdout_coefficients.csv"))
write_csv_safe(metrics,file.path(OUT_DIR,"random_study_holdout_metrics.csv"))
write_csv_safe(status,file.path(OUT_DIR,"random_study_holdout_status.csv"))
if(SAVE_HOLDOUT_PREDICTIONS)
  write_csv_safe(predictions,file.path(OUT_DIR,"random_study_holdout_predictions.csv"))

# ---------------- Performance summary and paper tables ----------------
valid <- metrics |>
  filter(status=="COMPLETED",prediction_status=="COMPLETED") |>
  mutate(
    holdout_pass=n_test>=MIN_TEST_OBS_RANDOM &
      is.finite(R2_test_original) & R2_test_original>0 &
      is.finite(cor_test_original) & cor_test_original>0.30 &
      is.finite(bias_test_original) & abs(bias_test_original)<=0.05
  )

summary_table <- valid |>
  group_by(response,target_id,model_config) |>
  summarise(
    n_completed_repeats=n(),
    median_test_fraction=median(n_test/(n_train+n_test),na.rm=TRUE),
    median_n_test=median(n_test,na.rm=TRUE),
    median_n_test_studies=median(n_test_studies,na.rm=TRUE),
    R2_median=median(R2_test_original,na.rm=TRUE),
    R2_Q25=quantile(R2_test_original,.25,na.rm=TRUE),
    R2_Q75=quantile(R2_test_original,.75,na.rm=TRUE),
    R2_P05=quantile(R2_test_original,.05,na.rm=TRUE),
    R2_P95=quantile(R2_test_original,.95,na.rm=TRUE),
    MAE_median=median(MAE_test_original,na.rm=TRUE),
    MAE_Q25=quantile(MAE_test_original,.25,na.rm=TRUE),
    MAE_Q75=quantile(MAE_test_original,.75,na.rm=TRUE),
    bias_median=median(bias_test_original,na.rm=TRUE),
    correlation_median=median(cor_test_original,na.rm=TRUE),
    proportion_R2_positive=mean(R2_test_original>0,na.rm=TRUE),
    proportion_passing=mean(holdout_pass,na.rm=TRUE),
    .groups="drop"
  ) |>
  arrange(response,target_id,desc(R2_median),MAE_median)
write_csv_safe(summary_table,file.path(OUT_DIR,"Table_main_random_study_holdout_performance.csv"))

# ---------------- Paper figures --------------------------------------
target_order <- summary_table |>
  group_by(response,target_id) |>
  summarise(best=median(R2_median,na.rm=TRUE),.groups="drop") |>
  arrange(response,best) |>
  pull(target_id)
valid <- valid |> mutate(
  target_id=factor(target_id,levels=unique(target_order)),
  model_config=factor(model_config,levels=c("HHLU_ONLY","HII_ONLY","HHLU_HII"))
)

p_r2 <- ggplot(valid,aes(R2_test_original,target_id,colour=model_config))+
  geom_vline(xintercept=0,linetype=2)+
  geom_boxplot(outlier.alpha=.18,position=position_dodge(width=.7))+
  facet_grid(response~.,scales="free_y",space="free_y")+
  coord_cartesian(xlim=c(-1,1))+
  labs(title="Repeated complete-study holdout performance",
       subtitle=paste0(N_REPEATS," random splits; complete studies comprise 20–25% of observations"),
       x="Original-scale test R² (display limited to −1 to 1)",y=NULL,colour="Predictors")+
  theme_bw(base_size=9)+theme(legend.position="bottom")
p_r2
ggsave(filename=file.path(FIG_DIR,"Figure_random_study_holdout_R2.png"),plot=p_r2,
       width=12,height=10,units="in",dpi=PAPER_DPI,bg="white")

p_mae <- ggplot(valid,aes(MAE_test_original,target_id,colour=model_config))+
  geom_boxplot(outlier.alpha=.18,position=position_dodge(width=.7))+
  facet_grid(response~.,scales="free_y",space="free_y")+
  labs(title="Repeated complete-study holdout error",
       x="Original-scale test MAE",y=NULL,colour="Predictors")+
  theme_bw(base_size=9)+theme(legend.position="bottom")
p_mae
ggsave(filename=file.path(FIG_DIR,"Figure_random_study_holdout_MAE.png"),plot=p_mae,
       width=12,height=10,units="in",dpi=PAPER_DPI,bg="white")

message("STEP 07B COMPLETE. Outputs: ",OUT_DIR)
