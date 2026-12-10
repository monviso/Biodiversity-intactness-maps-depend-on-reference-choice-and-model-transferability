#!/usr/bin/env python3
from __future__ import annotations
import argparse,json,os,random,sys
from pathlib import Path
import h5py,numpy as np,pandas as pd,torch,yaml
from torch import nn
from torch.utils.data import DataLoader
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"BII_corrected_validation"))
import cnn_core as core

def targets_matrix(sites,t):
 ids=sorted(t.target_id.dropna().astype(str).unique());names=["RA_INVARIANT"]+ids;Y=np.full((len(sites),len(names)),np.nan,np.float32);key={(str(r.site_id),str(r.study_id)):i for i,r in sites.iterrows()}
 for r in t.drop_duplicates(["site_id","study_id"]).itertuples():
  i=key.get((str(r.site_id),str(r.study_id)))
  if i is not None:Y[i,0]=getattr(r,"RA_raw",np.nan)
 ix={x:i+1 for i,x in enumerate(ids)}
 for r in t.itertuples():
  i=key.get((str(r.site_id),str(r.study_id)));j=ix.get(str(r.target_id))
  if i is not None and j is not None:Y[i,j]=getattr(r,"Cs_unweighted_raw",np.nan)
 return names,Y
def main():
 p=argparse.ArgumentParser();p.add_argument("--config",required=True);p.add_argument("--device",default="cuda");p.add_argument("--force",action="store_true");a=p.parse_args();cfg=yaml.safe_load(open(a.config));root=Path(cfg["project_root"]);out=Path(cfg["mapping"]["model_output_root"])/"cnn";out.mkdir(parents=True,exist_ok=True)
 sites=pd.read_parquet(root/"prepared/lmm_site_predictors.parquet").sort_values("row_index").reset_index(drop=True);sites.study_id=sites.study_id.astype(str);t=pd.read_csv(cfg["inputs"]["targets_csv"]);names,Yraw=targets_matrix(sites,t);Y=core.logit(Yraw)
 with h5py.File(root/"prepared/cnn_tensors.h5","r") as h:X=h["X"][:].astype("float32")
 chans=json.loads((root/"audit/predictor_channels.json").read_text());ci={x:i for i,x in enumerate(chans)};families={"HHLU":[ci[f"HHLU_{x}"] for x in cfg["predictors"]["hhlu_classes"]],"HII":[ci["HII"]],"WORLDPOP":[ci["WORLDPOP"]],"GLCLU":[i for x,i in ci.items() if x.startswith("GLCLU_")]}
 selected=pd.read_csv(root/"outputs_corrected/cnn/selected_configurations.csv");ep=pd.read_csv(root/"outputs_corrected/cnn/selected_refit_epochs.csv");epochs=dict(zip(ep.model_config,ep.selected_refit_epochs));studies=sites.study_id.to_numpy();train=np.flatnonzero(np.isfinite(Y).any(1));smap={s:i+1 for i,s in enumerate(sorted(set(studies[train])))};device=torch.device(a.device)
 configs=sorted(set(selected.model_config.astype(str))|{str(cfg["mapping"]["all_predictor_config"])})
 for n,config in enumerate(configs):
  artifact_path=out/f"CNN__{config}.pt"
  if artifact_path.exists() and artifact_path.stat().st_size>1024 and not a.force:
   print(f"[REUSE] {artifact_path}",flush=True);continue
  seed=42+n;random.seed(seed);np.random.seed(seed);torch.manual_seed(seed);torch.cuda.manual_seed_all(seed);channels=sorted(sum((families[x] for x in config.split("+")),[]));mean,sd=core.channel_stats(X,train,channels,int(cfg["cnn"]["normalization_max_sites"]),seed)
  ds=core.TensorSet(X,train,Y,studies,smap,channels,mean,sd);loader=DataLoader(ds,batch_size=int(cfg["cnn"]["batch_size"]),shuffle=True,num_workers=int(cfg["cnn"]["workers"]),pin_memory=True);model=core.Net(len(channels),Y.shape[1],len(smap),cfg["cnn"],True).to(device);opt=torch.optim.AdamW(model.parameters(),lr=float(cfg["cnn"]["learning_rate"]),weight_decay=float(cfg["cnn"]["weight_decay"]));fallback_epochs=float(np.nanmedian(list(epochs.values())));ne=max(1,int(round(epochs.get(config,fallback_epochs))))
  for e in range(ne):
   model.train();total=den=0.
   for x,s,y,m,_ in loader:
    x,s,y,m=x.to(device),s.to(device),y.to(device),m.to(device);pred=model(x,s);raw=nn.functional.smooth_l1_loss(pred,y,reduction="none")*m;loss=raw.sum()/m.sum().clamp_min(1)+float(cfg["cnn"]["study_embedding_l2"])*model.emb.weight[1:].pow(2).mean();opt.zero_grad(set_to_none=True);loss.backward();opt.step();total+=raw.sum().item();den+=m.sum().item()
   print(f"[REFIT] {config} epoch={e+1}/{ne} loss={total/max(1,den):.6f}",flush=True)
  with torch.no_grad():model.emb.weight[0].zero_()
  artifact={"state_dict":{k:v.detach().cpu() for k,v in model.state_dict().items()},"model_config":config,"channel_indices":channels,"channel_names":[chans[i] for i in channels],"channel_mean":mean.tolist(),"channel_sd":sd.tolist(),"output_names":names,"n_outputs":len(names),"n_studies":len(smap),"epochs":ne,"cnn_config":cfg["cnn"]}
  tmp=artifact_path.with_suffix(".pt.tmp");torch.save(artifact,tmp);os.replace(tmp,artifact_path);del model,opt,loader;torch.cuda.empty_cache()
 selected.to_csv(out/"selected_configurations.csv",index=False);(out/"CNN_REFIT_COMPLETE").write_text("complete\n")
if __name__=="__main__":main()

