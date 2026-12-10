# ======================================================================
# MIXED WITHIN-BETWEEN MODEL FUNCTIONS
# ======================================================================
# Must be sourced after 00_config.R and 00_utils.R.
# ======================================================================

# Shared mixed-model, diagnostics and transfer-test functions
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(lme4); library(lmerTest)
  library(broom.mixed); library(performance)
})

MODEL_CONFIGS <- c("HHLU_ONLY","HII_ONLY","HHLU_HII")
MIN_OBS <- if(exists("MIN_OBS_MODEL")) MIN_OBS_MODEL else 50L
MIN_STUDIES <- if(exists("MIN_STUDIES_MODEL")) MIN_STUDIES_MODEL else 5L
MIN_TEST_OBS <- if(exists("MIN_TEST_OBS_MODEL")) MIN_TEST_OBS_MODEL else 20L
MIN_TEST_STUDIES <- if(exists("MIN_TEST_STUDIES_MODEL")) MIN_TEST_STUDIES_MODEL else 3L

response_transform <- function(x,component) {
  if(component=="RA" && exists("transform_ra")) return(transform_ra(x))
  if(component=="Cs" && exists("transform_cs")) return(transform_cs(x))
  x
}

# Metrics must also be reported on the ecological response scale.  If custom
# inverse functions exist in 00_utils.R they take precedence.  The fallback
# matches the current workflow: RA is untransformed and Cs is logit-transformed.
inverse_response_transform <- function(x,component) {
  if(component=="RA" && exists("inverse_transform_ra"))
    return(inverse_transform_ra(x))
  if(component=="Cs" && exists("inverse_transform_cs"))
    return(inverse_transform_cs(x))
  
  # If 00_utils.R supplies only the forward transformation, construct a
  # stable numerical inverse over the valid ecological response range [0,1].
  forward_name <- if(component=="RA") "transform_ra" else "transform_cs"
  if(exists(forward_name,inherits=TRUE)) {
    forward <- get(forward_name,inherits=TRUE)
    raw_grid <- seq(0,1,length.out=10001L)
    transformed_grid <- suppressWarnings(forward(raw_grid))
    ok <- is.finite(raw_grid) & is.finite(transformed_grid)
    inv <- tibble::tibble(tx=transformed_grid[ok],raw=raw_grid[ok]) |>
      dplyr::group_by(tx) |>
      dplyr::summarise(raw=mean(raw),.groups="drop") |>
      dplyr::arrange(tx)
    if(nrow(inv)>=2L) return(stats::approx(inv$tx,inv$raw,xout=x,rule=2)$y)
  }
  
  # Final fallbacks match the expected current transformations.
  if(component=="Cs") stats::plogis(x) else x
}

prediction_metrics <- function(observed,predicted,prefix) {
  ok <- is.finite(observed) & is.finite(predicted)
  observed <- observed[ok]; predicted <- predicted[ok]
  if(length(observed)<3L || stats::sd(observed)==0) {
    return(setNames(rep(NA_real_,5L),paste0(c("R2_","RMSE_","MAE_","bias_","cor_"),prefix)))
  }
  c(
    setNames(1-sum((observed-predicted)^2)/sum((observed-mean(observed))^2),paste0("R2_",prefix)),
    setNames(sqrt(mean((observed-predicted)^2)),paste0("RMSE_",prefix)),
    setNames(mean(abs(observed-predicted)),paste0("MAE_",prefix)),
    setNames(mean(predicted-observed),paste0("bias_",prefix)),
    setNames(stats::cor(observed,predicted),paste0("cor_",prefix))
  )
}

config_terms <- function(d,config) {
  hh <- paste0("HHLU_",HHLU_FRACTION_CLASSES)
  hh <- hh[hh %in% names(d)]
  switch(config,HHLU_ONLY=hh,HII_ONLY="HII_z",HHLU_HII=c(hh,"HII_z"))
}

make_formula <- function(config) {
  hh <- paste0("HHLU_",HHLU_FRACTION_CLASSES)
  tt <- switch(config,HHLU_ONLY=hh,HII_ONLY="HII_z",HHLU_HII=c(hh,"HII_z"))
  intercept <- if(config=="HII_ONLY") "1" else "0"
  as.formula(paste(".Y ~",paste(c(intercept,tt),collapse=" + "),"+ (1|study_id)"))
}

empty_result <- function(meta,status,n_train=0L,n_test=NA_integer_,message=NA_character_) {
  list(model=NULL,coefficients=tibble(),metrics=tibble(
    !!!meta,status=status,message=message,n_train=n_train,n_test=n_test),
    status=tibble(!!!meta,status=status,message=message,n_train=n_train,n_test=n_test),
    predictions=tibble())
}

fit_model <- function(train,test=NULL,response_name,response_component,config,target_id,
                      sensitivity="BASELINE",group_var=NA_character_,group=NA_character_,
                      design_levels=NULL) {
  meta <- list(response=response_component,target_id=target_id,model_config=config,
               sensitivity=sensitivity,group_var=group_var,group=group)
  terms <- config_terms(train,config)
  needed <- c(response_name,"study_id",terms)
  train <- train |> filter(complete.cases(across(all_of(needed))))
  if(nrow(train)<MIN_OBS || n_distinct(train$study_id)<MIN_STUDIES ||
     sd(train[[response_name]],na.rm=TRUE)==0)
    return(empty_result(meta,"Not enough points",nrow(train),if(is.null(test)) NA_integer_ else nrow(test)))
  if(any(vapply(train[terms],function(x) sd(x,na.rm=TRUE)==0,logical(1))))
    return(empty_result(meta,"Not enough predictor variation",nrow(train),if(is.null(test)) NA_integer_ else nrow(test)))
  
  train$.Y <- response_transform(train[[response_name]],response_component)
  f <- make_formula(config)
  ctrl <- lmerControl(optimizer="bobyqa",optCtrl=list(maxfun=2e5),check.conv.singular="ignore")
  mod <- tryCatch(lmerTest::lmer(f,train,REML=FALSE,control=ctrl),error=function(e)e)
  if(inherits(mod,"error")) return(empty_result(meta,"Fit failed",nrow(train),
                                                if(is.null(test)) NA_integer_ else nrow(test),conditionMessage(mod)))
  
  co <- broom.mixed::tidy(mod,effects="fixed",conf.int=TRUE,conf.method="Wald") |>
    mutate(!!!meta,predictor=term,significant=!is.na(p.value)&p.value<0.05)
  r2 <- suppressWarnings(performance::r2_nakagawa(mod))
  vc <- as.data.frame(VarCorr(mod)); sv <- vc$vcov[vc$grp=="study_id"][1]; rv <- sigma(mod)^2
  fitted_fixed <- predict(mod,re.form=NA)
  fitted_original <- inverse_response_transform(fitted_fixed,response_component)
  train_original <- train[[response_name]]
  metrics <- tibble(!!!meta,status="COMPLETED",message=NA_character_,n_train=nrow(train),
                    n_test=if(is.null(test)) NA_integer_ else nrow(test),n_studies=n_distinct(train$study_id),
                    AIC=AIC(mod),BIC=BIC(mod),logLik=as.numeric(logLik(mod)),
                    R2_marginal=unname(r2$R2_marginal),R2_conditional=unname(r2$R2_conditional),
                    fixed_explained_variance=var(fitted_fixed)/var(train$.Y),
                    random_variance=sv,residual_variance=rv,ICC=sv/(sv+rv),
                    RMSE_train=sqrt(mean((train$.Y-fitted_fixed)^2)),MAE_train=mean(abs(train$.Y-fitted_fixed)),
                    RMSE_train_original=sqrt(mean((train_original-fitted_original)^2)),
                    MAE_train_original=mean(abs(train_original-fitted_original)),
                    singular=isSingular(mod,tol=1e-4),converged=is.null(mod@optinfo$conv$lme4$messages))
  
  pr <- tibble()
  if(!is.null(test)) {
    test <- test |> filter(complete.cases(across(all_of(c(response_name,terms)))))
    n_test_obs <- nrow(test)
    n_test_studies <- n_distinct(test$study_id)
    metrics <- metrics |> mutate(n_test=n_test_obs,n_test_studies=n_test_studies)
    if(n_test_obs<MIN_TEST_OBS || n_test_studies<MIN_TEST_STUDIES) {
      metrics <- metrics |> mutate(
        prediction_status="Not enough test points",
        R2_test=NA_real_,RMSE_test=NA_real_,MAE_test=NA_real_,bias_test=NA_real_,cor_test=NA_real_,
        R2_test_original=NA_real_,RMSE_test_original=NA_real_,MAE_test_original=NA_real_,
        bias_test_original=NA_real_,cor_test_original=NA_real_)
    } else if(sd(test[[response_name]],na.rm=TRUE)>0) {
      test$.Y <- response_transform(test[[response_name]],response_component)
      pp <- tryCatch(as.numeric(predict(mod,newdata=test,re.form=NA,allow.new.levels=TRUE)),error=function(e) rep(NA_real_,nrow(test)))
      pp_original <- inverse_response_transform(pp,response_component)
      pr <- test |> transmute(site_id,study_id,
                              observed=.Y,predicted=pp,
                              observed_model_scale=.Y,predicted_model_scale=pp,
                              observed_original_scale=.data[[response_name]],predicted_original_scale=pp_original,
                              !!!meta)
      mm <- prediction_metrics(pr$observed_model_scale,pr$predicted_model_scale,"test")
      oo <- prediction_metrics(pr$observed_original_scale,pr$predicted_original_scale,"test_original")
      metrics <- metrics |> mutate(prediction_status="COMPLETED",
                                   R2_test=mm[["R2_test"]],RMSE_test=mm[["RMSE_test"]],MAE_test=mm[["MAE_test"]],
                                   bias_test=mm[["bias_test"]],cor_test=mm[["cor_test"]],
                                   R2_test_original=oo[["R2_test_original"]],RMSE_test_original=oo[["RMSE_test_original"]],
                                   MAE_test_original=oo[["MAE_test_original"]],bias_test_original=oo[["bias_test_original"]],
                                   cor_test_original=oo[["cor_test_original"]])
    } else metrics <- metrics |> mutate(prediction_status="No test response variation",
                                        R2_test=NA_real_,RMSE_test=NA_real_,MAE_test=NA_real_,bias_test=NA_real_,cor_test=NA_real_,
                                        R2_test_original=NA_real_,RMSE_test_original=NA_real_,MAE_test_original=NA_real_,
                                        bias_test_original=NA_real_,cor_test_original=NA_real_)
  }
  list(model=mod,coefficients=co,metrics=metrics,status=metrics |> select(any_of(c(names(meta),"status","message","n_train","n_test","singular","converged"))),predictions=pr)
}

run_configs <- function(train,test=NULL,response_name,response_component,target_id,
                        sensitivity="BASELINE",group_var=NA_character_,group=NA_character_) {
  lapply(MODEL_CONFIGS,function(cfg) fit_model(train,test,response_name,response_component,cfg,target_id,
                                               sensitivity,group_var,group))
}

run_sensitivity <- function(data,response_name,response_component,target_id,group_var) {
  if (!group_var %in% names(data)) {
    stop("Sensitivity grouping column missing: `",group_var,"`")
  }
  groups <- sort(unique(na.omit(as.character(data[[group_var]]))))
  if (!length(groups)) {
    stop("No non-missing sensitivity groups in `",group_var,
         "` for target `",target_id,"`")
  }
  out <- list()
  for(g in groups) {
    inside <- data[as.character(data[[group_var]])==g,,drop=FALSE]
    outside <- data[as.character(data[[group_var]])!=g,,drop=FALSE]
    out <- c(out,run_configs(outside,inside,response_name,response_component,target_id,
                             "ALL_MINUS_ONE",group_var,g))
    out <- c(out,run_configs(inside,outside,response_name,response_component,target_id,
                             "ONLY_ONE",group_var,g))
  }
  list(coefficients=bind_rows(lapply(out,`[[`,"coefficients")),
       metrics=bind_rows(lapply(out,`[[`,"metrics")),
       status=bind_rows(lapply(out,`[[`,"status")),
       predictions=bind_rows(lapply(out,`[[`,"predictions")))
}
