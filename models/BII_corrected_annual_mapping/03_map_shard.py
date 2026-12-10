#!/usr/bin/env python3
from __future__ import annotations
import argparse,json,os,sys
from pathlib import Path
import numpy as np,pandas as pd,rasterio,torch,yaml
from rasterio.features import rasterize
from rasterio.transform import Affine
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE.parent/"BII_corrected_validation"));import cnn_core as core
import raster_utils as ru

def sigmoid(x):return 1/(1+np.exp(-np.clip(x,-40,40)))
def band_name(scope,config,target):return f"{scope}|{config}|{target}"

def main():
 p=argparse.ArgumentParser();p.add_argument("--config",required=True);p.add_argument("--aoi",choices=["congo","amazon"],required=True);p.add_argument("--architecture",choices=["LMM","CNN"],required=True);p.add_argument("--year",type=int,required=True);p.add_argument("--device",default="cuda");a=p.parse_args();cfg=yaml.safe_load(open(a.config));m=cfg["mapping"];aoi=a.aoi;arch=a.architecture;year=a.year
 gs=ru.geometries(cfg["aois"][aoi]["boundary"],m["crs"]);tr,W,H=ru.grid(gs,float(m["resolution_m"]));mask=rasterize([(g,1) for g in gs],out_shape=(H,W),transform=tr,fill=0,dtype="uint8").astype(bool);block=int(m["output_block_pixels"]);context=int(m["context_pixels"]);left=context//2;right=context-1-left
 tiles=Path(m["tile_root"])/str(year)/aoi/arch;tiles.mkdir(parents=True,exist_ok=True);blocks=[(r,c,min(block,H-r),min(block,W-c)) for r in range(0,H,block) for c in range(0,W,block) if mask[r:min(r+block,H),c:min(c+block,W)].any()]
 all_config=str(m["all_predictor_config"])
 if arch=="LMM":
  co=pd.read_csv(Path(m["model_output_root"])/"lmm/fixed_effect_coefficients.csv")
  if "model_scope" not in co:raise RuntimeError("LMM coefficients predate selected/all refit; rerun 01_refit_selected_lmm.R")
  specs=co[["model_scope","model_config","target_id"]].drop_duplicates().sort_values(["model_scope","target_id"]);bands=[band_name(x.model_scope,x.model_config,x.target_id) for x in specs.itertuples()]
 else:
  sel=pd.read_csv(Path(m["model_output_root"])/"cnn/selected_configurations.csv");targets=list(dict.fromkeys(["RA_INVARIANT"]+sorted(sel.loc[sel.target_id.ne("RA_INVARIANT"),"target_id"].astype(str).unique())));spec_rows=[]
  for row in sel.itertuples():spec_rows.append(("selected",str(row.model_config),str(row.target_id)))
  for target in targets:spec_rows.append(("all",all_config,target))
  specs=pd.DataFrame(spec_rows,columns=["model_scope","model_config","target_id"]).drop_duplicates().sort_values(["model_scope","target_id"]);bands=[band_name(x.model_scope,x.model_config,x.target_id) for x in specs.itertuples()];device=torch.device(a.device);models={}
  for config in specs.model_config.unique():
   art=torch.load(Path(m["model_output_root"])/"cnn"/f"CNN__{config}.pt",map_location="cpu",weights_only=False);model=core.Net(len(art["channel_names"]),art["n_outputs"],art["n_studies"],art["cnn_config"],True);model.load_state_dict(art["state_dict"]);model.to(device).eval();models[config]=(model,art)
 print(f"[MAP] year={year} aoi={aoi} architecture={arch} blocks={len(blocks)} bands={len(bands)}",flush=True)
 for k,(r,c,h,w) in enumerate(blocks,1):
  out=tiles/f"block_r{r}_c{c}_h{h}_w{w}.tif"
  if out.exists() and out.stat().st_size>1024:continue
  if arch=="CNN":rtr=tr*Affine.translation(c-left,r-left);arrays=ru.read_predictors(cfg,year,rtr,w+left+right,h+left+right)
  else:rtr=tr*Affine.translation(c,r);arrays=ru.read_predictors(cfg,year,rtr,w,h)
  pred=np.full((len(bands),h,w),float(m["nodata"]),np.float32);local=mask[r:r+h,c:c+w]
  if arch=="LMM":
   for j,row in enumerate(specs.itertuples()):
    q=co[(co.model_scope==row.model_scope)&(co.target_id==row.target_id)];eta=np.zeros((h,w),np.float32);valid=local.copy()
    for z in q.itertuples():
     if z.term=="(Intercept)":eta+=z.estimate
     else:eta+=arrays[z.term]*z.estimate;valid&=np.isfinite(arrays[z.term])
    v=sigmoid(eta);pred[j,valid]=v[valid]
  else:
   band_index={(x.model_scope,x.model_config,x.target_id):j for j,x in enumerate(specs.itertuples())}
   for config,(model,art) in models.items():
    z=np.stack([arrays[x] for x in art["channel_names"]]);views=np.lib.stride_tricks.sliding_window_view(z,(context,context),axis=(1,2)).transpose(1,2,0,3,4);flat=views.reshape(h*w,len(art["channel_names"]),context,context);logits=np.empty((h*w,art["n_outputs"]),np.float32);bs=int(m["inference_batch_size"]);mean=np.asarray(art["channel_mean"],np.float32)[None,:,None,None];sd=np.asarray(art["channel_sd"],np.float32)[None,:,None,None];usable=np.empty(h*w,dtype=bool)
    for st in range(0,h*w,bs):
     raw=np.array(flat[st:st+bs],copy=True);val=np.isfinite(raw);usable[st:st+len(raw)]=val.reshape(len(raw),len(art["channel_names"]),-1).any(2).all(1);x=np.nan_to_num((raw-mean)/sd,nan=0,posinf=0,neginf=0);x=np.concatenate([x,val.astype("float32")],1);tx=torch.from_numpy(x).to(device);study=torch.zeros(len(tx),dtype=torch.long,device=device)
     with torch.no_grad():logits[st:st+len(tx)]=model(tx,study).cpu().numpy()
    probs=sigmoid(logits).reshape(h,w,-1);oi={x:i for i,x in enumerate(art["output_names"])}
    for row in specs[specs.model_config.eq(config)].itertuples():
     v=probs[:,:,oi[row.target_id]];good=local&usable.reshape(h,w)&np.isfinite(v);pred[band_index[(row.model_scope,row.model_config,row.target_id)],good]=v[good]
  profile={"driver":"GTiff","width":w,"height":h,"count":len(bands),"dtype":"float32","crs":m["crs"],"transform":tr*Affine.translation(c,r),"nodata":float(m["nodata"]),"compress":m["compress"],"tiled":True,"bigtiff":"IF_SAFER"};tmp=out.with_suffix(f".tmp.{os.getpid()}.tif")
  with rasterio.open(tmp,"w",**profile) as dst:
   dst.write(pred)
   for j,name in enumerate(bands,1):dst.set_band_description(j,name)
  os.replace(tmp,out)
  if k%25==0 or k==len(blocks):print(f"[DONE] {k}/{len(blocks)}",flush=True)
 (tiles/"MAP_COMPLETE").write_text(json.dumps({"year":year,"aoi":aoi,"architecture":arch,"blocks":len(blocks),"bands":len(bands)})+"\n")

if __name__=="__main__":main()
