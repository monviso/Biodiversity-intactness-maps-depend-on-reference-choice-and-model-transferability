#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table); library(yaml); library(lme4); library(lmerTest)
  library(performance); library(broom.mixed); library(arrow)
})

args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop("Usage: Rscript 03_run_lmm_corrected.R config.yml")
cfg <- yaml::read_yaml(args[[1]])
ROOT <- cfg$project_root
OUT <- file.path(ROOT,"outputs_corrected","lmm")
CACHE <- file.path(ROOT,"cache_corrected","lmm")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE); dir.create(CACHE,recursive=TRUE,showWarnings=FALSE)

parquet_path <- file.path(ROOT,"prepared","lmm_site_predictors.parquet")
sites <- if(file.exists(parquet_path)) as.data.table(arrow::read_parquet(parquet_path)) else fread(file.path(ROOT,"prepared","lmm_site_predictors.csv"))
sites[,study_id:=as.character(study_id)]
targets <- fread(cfg$inputs$targets_csv)
targets <- targets[observation_year>=cfg$predictors$year_min & observation_year<=cfg$predictors$year_max]
targets[,study_id:=as.character(study_id)]
manifest <- fread(file.path(ROOT,"validation_design","study_split_manifest.csv"),colClasses="character")
registry <- fread(file.path(ROOT,"validation_design","study_registry.csv"),colClasses="character")
design_hash <- paste0(unname(tools::md5sum(file.path(ROOT,"validation_design","study_split_manifest.csv"))),
                      unname(tools::md5sum(args[[1]])))
CACHE <- file.path(CACHE,paste0("corrected_v1_",substr(design_hash,1,12)))
dir.create(CACHE,recursive=TRUE,showWarnings=FALSE)

hh <- paste0("HHLU_",unlist(cfg$predictors$hhlu_classes))
gl <- c("GLCLU_tree_prop","GLCLU_tree_height","GLCLU_tall15_prop","GLCLU_gt25_prop",
        "GLCLU_wet_tree_prop","GLCLU_shortveg_prop","GLCLU_water_prop","GLCLU_crop_prop","GLCLU_built_prop")
family_terms <- list(HHLU=hh,HII="HII",GLCLU=gl,WORLDPOP="WORLDPOP")
families <- unlist(cfg$predictors$families)
configs <- unlist(lapply(seq_along(families),function(k)
  combn(families,k,FUN=function(z) paste(z,collapse="+"))))

safe <- function(x) gsub("[^A-Za-z0-9_.-]+","_",x)
logit01 <- function(x) qlogis(pmin(pmax(as.numeric(x),1e-4),1-1e-4))
metric <- function(obs,pred) {
  ok<-is.finite(obs)&is.finite(pred);obs<-obs[ok];pred<-pred[ok]
  if(length(obs)<3L||sd(obs)==0) return(list(n_test=length(obs),test_R2=NA_real_,test_RMSE=NA_real_,test_MAE=NA_real_,test_bias=NA_real_,test_cor=NA_real_))
  list(n_test=length(obs),test_R2=1-sum((obs-pred)^2)/sum((obs-mean(obs))^2),
       test_RMSE=sqrt(mean((obs-pred)^2)),test_MAE=mean(abs(obs-pred)),
       test_bias=mean(pred-obs),test_cor=suppressWarnings(cor(obs,pred)))
}
terms_for <- function(config,d) {
  z<-unlist(family_terms[strsplit(config,"+",fixed=TRUE)[[1]]],use.names=FALSE)
  z[z%in%names(d)]
}
formula_for <- function(config,terms) {
  fixed<-paste(terms,collapse=" + ")
  lhs<-if(grepl("(^|\\+)HHLU(\\+|$)",config)) paste("0 +",fixed) else fixed
  as.formula(paste(".Y ~",lhs,"+ (1|study_id)"))
}

setkey(sites,site_id,study_id);setkey(targets,site_id,study_id)
ra <- merge(unique(targets[,.(site_id,study_id,RA_raw)]),sites,by=c("site_id","study_id"),all=FALSE)
cs <- merge(targets,sites,by=c("site_id","study_id"),all=FALSE,suffixes=c("","_predictor"))
datasets <- c(list(RA_INVARIANT=list(component="RA",target_id="RA_INVARIANT",data=ra,response="RA_raw")),
              lapply(split(cs,cs$target_id),function(d) list(component="Cs",target_id=unique(d$target_id),data=d,response="Cs_unweighted_raw")))

fit_one <- function(d,train_studies,test_studies,ds,config,analysis,replicate=0L,group="") {
  tt<-terms_for(config,d);need<-c(ds$response,"study_id",tt)
  train<-d[study_id%chin%train_studies];test<-d[study_id%chin%test_studies]
  train<-train[complete.cases(train[,..need])]
  varying<-tt[vapply(train[,..tt],function(x) sd(x,na.rm=TRUE)>0,logical(1))]
  base<-list(architecture="LMM",component=ds$component,target_id=ds$target_id,model_config=config,
             analysis=analysis,replicate=replicate,group=group,n_train=nrow(train),
             n_studies_train=uniqueN(train$study_id),n_studies_test=uniqueN(test$study_id))
  if(nrow(train)<cfg$validation$minimum_training_observations || uniqueN(train$study_id)<cfg$validation$minimum_training_studies || !length(varying))
    return(list(metrics=as.data.table(c(base,list(status="INSUFFICIENT"))),coefficients=data.table(),predictions=data.table()))
  train[,.Y:=logit01(get(ds$response))]
  fit<-tryCatch(lmerTest::lmer(formula_for(config,varying),train,REML=FALSE,
                control=lmerControl(optimizer="bobyqa",optCtrl=list(maxfun=cfg$lmm$optimizer_maxfun),check.conv.singular="ignore")),error=function(e)e)
  if(inherits(fit,"error")) return(list(metrics=as.data.table(c(base,list(status="FAILED",message=conditionMessage(fit)))),coefficients=data.table(),predictions=data.table()))
  test<-test[complete.cases(test[,c(ds$response,varying),with=FALSE])]
  pp<-tryCatch(plogis(predict(fit,newdata=test,re.form=NA,allow.new.levels=TRUE)),error=function(e) rep(NA_real_,nrow(test)))
  mm<-metric(test[[ds$response]],pp)
  fixed_train<-predict(fit,re.form=NA);conditional_train<-predict(fit)
  train_fixed<-metric(train[[ds$response]],plogis(fixed_train))
  train_conditional<-metric(train[[ds$response]],plogis(conditional_train))
  denom<-sum((train$.Y-mean(train$.Y))^2)
  fixed_deviance<-if(denom>0) 1-sum((train$.Y-fixed_train)^2)/denom else NA_real_
  conditional_deviance<-if(denom>0) 1-sum((train$.Y-conditional_train)^2)/denom else NA_real_
  r2<-suppressWarnings(performance::r2_nakagawa(fit));vv<-as.data.frame(VarCorr(fit));sv<-vv$vcov[vv$grp=="study_id"][1];rv<-sigma(fit)^2
  met<-as.data.table(c(base,list(status="COMPLETED",AIC=AIC(fit),BIC=BIC(fit),logLik=as.numeric(logLik(fit)),
      R2_marginal=unname(r2$R2_marginal),R2_conditional=unname(r2$R2_conditional),random_variance=sv,
      residual_variance=rv,ICC=sv/(sv+rv),singular=isSingular(fit,tol=1e-4),
      train_fixed_R2=train_fixed$test_R2,train_conditional_R2=train_conditional$test_R2,
      fixed_explained_deviance=fixed_deviance,conditional_explained_deviance=conditional_deviance),mm))
  if(analysis=="DEV_MC") return(list(metrics=met,coefficients=data.table(),predictions=data.table()))
  co<-tryCatch(as.data.table(broom.mixed::tidy(fit,effects="fixed",conf.int=TRUE)),error=function(e)data.table())
  if(nrow(co)) for(n in names(base)) co[,(n):=base[[n]]]
  pr<-test[,.(site_id,study_id,observed=get(ds$response))];pr[,predicted:=pp]
  for(n in names(base)) pr[,(n):=base[[n]]]
  list(metrics=met,coefficients=co,predictions=pr)
}

cached <- function(ds,config,analysis,replicate,group,train_studies,test_studies) {
  tag<-safe(paste(analysis,replicate,group,ds$component,ds$target_id,config,sep="__"));path<-file.path(CACHE,paste0(tag,".rds"))
  if(file.exists(path)) return(readRDS(path))
  z<-fit_one(ds$data,train_studies,test_studies,ds,config,analysis,replicate,group)
  tmp<-paste0(path,".tmp.",Sys.getpid());saveRDS(z,tmp);file.rename(tmp,path);z
}

split_ids<-sort(unique(manifest[split_type=="DEV_MC",split_id]))
tasks<-CJ(dataset=seq_along(datasets),config=configs,split_id=split_ids,unique=TRUE)
NCORES<-max(1L,as.integer(Sys.getenv("SLURM_CPUS_PER_TASK","1")))
screen<-parallel::mclapply(seq_len(nrow(tasks)),function(i) {
  q<-tasks[i];sp<-manifest[split_id==q$split_id];rep<-as.integer(sub(".*_","",q$split_id))
  cached(datasets[[q$dataset]],q$config,"DEV_MC",rep,"",sp[role=="train",study_id],sp[role=="test",study_id])$metrics
},mc.cores=NCORES,mc.preschedule=FALSE)
screen_metrics<-rbindlist(screen,fill=TRUE)
fwrite(screen_metrics,file.path(OUT,"screening_metrics.csv"))

ranked<-screen_metrics[status=="COMPLETED" & is.finite(test_R2),.(
  median_R2=median(test_R2),positive_R2_fraction=mean(test_R2>0),median_MAE=median(test_MAE),n_splits=.N),
  by=.(component,target_id,model_config)]
setorder(ranked,component,target_id,-median_R2,-positive_R2_fraction,median_MAE,model_config)
selected<-ranked[,head(.SD,1),by=.(component,target_id)];selected[,architecture:="LMM"]
fwrite(ranked,file.path(OUT,"ranked_configurations.csv"));fwrite(selected,file.path(OUT,"selected_configurations.csv"))

lock<-manifest[split_id=="LOCKED_TEST"];dev_st<-lock[role=="train",study_id];locked_st<-lock[role=="test",study_id]
final<-list();k<-0L
for(i in seq_along(datasets)) {
  ds<-datasets[[i]];config<-selected[component==ds$component & target_id==ds$target_id,model_config][1]
  if(is.na(config)) next
  k<-k+1L;final[[k]]<-cached(ds,config,"LOCKED_TEST",0L,"",dev_st,locked_st)
}
fwrite(rbindlist(lapply(final,`[[`,"metrics"),fill=TRUE),file.path(OUT,"locked_test_metrics.csv"))
fwrite(rbindlist(lapply(final,`[[`,"coefficients"),fill=TRUE),file.path(OUT,"locked_test_coefficients.csv"))
fwrite(rbindlist(lapply(final,`[[`,"predictions"),fill=TRUE),file.path(OUT,"locked_test_predictions.csv"))

biome_results<-list();k<-0L;excluded<-unlist(cfg$validation$exclude_biome_labels)
devreg<-registry[locked_role=="development"]
for(g in setdiff(sort(unique(devreg$biome)),excluded)) {
  held<-devreg[biome==g,study_id]
  if(length(held)<cfg$validation$minimum_test_studies) next
  train<-setdiff(dev_st,held)
  for(i in seq_along(datasets)) {
    ds<-datasets[[i]];config<-selected[component==ds$component & target_id==ds$target_id,model_config][1]
    if(is.na(config)) next
    k<-k+1L;biome_results[[k]]<-cached(ds,config,"BIOME_ALL_MINUS_ONE",0L,g,train,held)
  }
}
fwrite(rbindlist(lapply(biome_results,`[[`,"metrics"),fill=TRUE),file.path(OUT,"biome_transfer_metrics.csv"))
fwrite(rbindlist(lapply(biome_results,`[[`,"predictions"),fill=TRUE),file.path(OUT,"biome_transfer_predictions.csv"))
writeLines("complete",file.path(OUT,"LMM_COMPLETE"))
