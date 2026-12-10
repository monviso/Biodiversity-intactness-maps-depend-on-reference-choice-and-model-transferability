#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(yaml);library(lme4);library(lmerTest);library(arrow)})
a<-commandArgs(trailingOnly=TRUE);if(length(a)!=1L)stop("Usage: Rscript 01_refit_selected_lmm.R config.yml")
c<-yaml::read_yaml(a[[1]]);root<-c$project_root;out<-file.path(c$mapping$model_output_root,"lmm");dir.create(out,recursive=TRUE,showWarnings=FALSE)
p<-file.path(root,"prepared","lmm_site_predictors.parquet");sites<-if(file.exists(p))as.data.table(arrow::read_parquet(p))else fread(file.path(root,"prepared","lmm_site_predictors.csv"))
targets<-fread(c$inputs$targets_csv);sites[,study_id:=as.character(study_id)];targets[,study_id:=as.character(study_id)]
sel<-fread(file.path(root,"outputs_corrected","lmm","selected_configurations.csv"));fwrite(sel,file.path(out,"selected_configurations.csv"))
hh<-paste0("HHLU_",unlist(c$predictors$hhlu_classes));gl<-c("GLCLU_tree_prop","GLCLU_tree_height","GLCLU_tall15_prop","GLCLU_gt25_prop","GLCLU_wet_tree_prop","GLCLU_shortveg_prop","GLCLU_water_prop","GLCLU_crop_prop","GLCLU_built_prop")
fam<-list(HHLU=hh,HII="HII",GLCLU=gl,WORLDPOP="WORLDPOP");all_config<-as.character(c$mapping$all_predictor_config);logit01<-function(x)qlogis(pmin(pmax(as.numeric(x),1e-4),1-1e-4))
setkey(sites,site_id,study_id);setkey(targets,site_id,study_id)
ra<-merge(unique(targets[,.(site_id,study_id,RA_raw)]),sites,by=c("site_id","study_id"));cs<-merge(targets,sites,by=c("site_id","study_id"),suffixes=c("","_predictor"))
datasets<-c(list(RA_INVARIANT=list(component="RA",data=ra,response="RA_raw")),lapply(split(cs,cs$target_id),function(x)list(component="Cs",data=x,response="Cs_unweighted_raw")))
rows<-list();k<-0L
for(target in names(datasets)){
 ds<-datasets[[target]];selected_config<-sel[component==ds$component&target_id==target,model_config][1];if(is.na(selected_config))next
 for(scope in c("selected","all")){
  config<-if(scope=="selected")selected_config else all_config
  terms<-unlist(fam[strsplit(config,"+",fixed=TRUE)[[1]]],use.names=FALSE);d<-copy(ds$data);need<-c(ds$response,"study_id",terms);d<-d[complete.cases(d[,..need])]
  varying<-terms[vapply(d[,..terms],function(x)sd(x,na.rm=TRUE)>0,logical(1))];d[,.Y:=logit01(get(ds$response))]
  rhs<-paste(varying,collapse=" + ");if("HHLU"%in%strsplit(config,"+",fixed=TRUE)[[1]])rhs<-paste("0 +",rhs)
  fit<-lmerTest::lmer(as.formula(paste(".Y ~",rhs,"+ (1|study_id)")),d,REML=FALSE,control=lmerControl(optimizer="bobyqa",optCtrl=list(maxfun=200000),check.conv.singular="ignore"))
  b<-fixef(fit,add.dropped=FALSE);k<-k+1L;rows[[k]]<-data.table(model_scope=scope,component=ds$component,target_id=target,model_config=config,term=names(b),estimate=as.numeric(b),n_train=nrow(d),n_studies=uniqueN(d$study_id))
  saveRDS(fit,file.path(out,paste0("LMM__",scope,"__",gsub("[^A-Za-z0-9_.-]+","_",target),".rds")))
 }
}
fwrite(rbindlist(rows),file.path(out,"fixed_effect_coefficients.csv"));file.create(file.path(out,"LMM_REFIT_COMPLETE"));cat("[DONE] selected and all-predictor LMM fixed effects\n")

