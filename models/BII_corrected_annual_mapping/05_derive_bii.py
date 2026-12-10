#!/usr/bin/env python3
from __future__ import annotations
import argparse,csv,re,subprocess
from pathlib import Path
import numpy as np,pandas as pd,rasterio,yaml

def safe(x):return re.sub(r"[^A-Za-z0-9_.-]+","_",str(x)).strip("_")
def config_label(x):
 names={"HHLU":"HHLU","HII":"HII","GLCLU":"GLCLU","WORLDPOP":"WorldPop"}
 return "-".join(names.get(z,z) for z in str(x).split("+"))
def bii_name(year,arch,scope,ra_config,cs_config,target):
 if scope=="all":return f"{year}_{arch}_all_BII_{safe(target)}.tif"
 return f"{year}_{arch}_selected_RA-{config_label(ra_config)}_Cs-{config_label(cs_config)}_BII_{safe(target)}.tif"
def multiply(a,b,out,nodata):
 with rasterio.open(a) as x,rasterio.open(b) as y:
  if (x.width,x.height,x.transform,x.crs)!=(y.width,y.height,y.transform,y.crs):raise RuntimeError(f"Grid mismatch: {a} vs {b}")
  profile=x.profile.copy()
  with rasterio.open(out,"w",**profile) as z:
   for _,w in x.block_windows(1):
    p=x.read(1,window=w);q=y.read(1,window=w);ok=(p!=nodata)&(q!=nodata)&np.isfinite(p)&np.isfinite(q);r=np.full(p.shape,nodata,np.float32);r[ok]=np.clip(p[ok]*q[ok],0,1);z.write(r,1,window=w)

def main():
 p=argparse.ArgumentParser();p.add_argument("--config",required=True);p.add_argument("--aoi",choices=["congo","amazon"],required=True);p.add_argument("--architecture",choices=["LMM","CNN"],required=True);p.add_argument("--year",type=int,required=True);a=p.parse_args();cfg=yaml.safe_load(open(a.config));root=Path(cfg["aois"][a.aoi]["output_root"])/a.architecture/str(a.year)
 if not (root/"MOSAIC_COMPLETE").exists():raise RuntimeError(f"Missing mosaic marker: {root}")
 manifest=pd.read_csv(root/"component_manifest.csv");bdir=root/"bii";bdir.mkdir(exist_ok=True);nodata=float(cfg["mapping"]["nodata"]);rows=[]
 for scope in ("selected","all"):
  group=manifest[manifest.model_scope.eq(scope)];ra=group[group.target_id.eq("RA_INVARIANT")]
  if len(ra)!=1:raise RuntimeError(f"Expected one {scope} RA, found {len(ra)}")
  ra_row=ra.iloc[0]
  for cs in group[group.component.eq("Cs")].itertuples():
   path=bdir/bii_name(a.year,a.architecture,scope,ra_row.model_config,cs.model_config,cs.target_id);multiply(ra_row.path,cs.path,path,nodata);subprocess.run(["gdaladdo","-r","average",str(path),"2","4","8","16"],check=True);rows.append([a.year,a.aoi,a.architecture,scope,ra_row.model_config,cs.model_config,cs.target_id,path])
 final_manifest=root/"bii_manifest.csv"
 with final_manifest.open("w",newline="") as f:
  w=csv.writer(f);w.writerow(["year","aoi","architecture","model_scope","ra_model_config","cs_model_config","target_id","path"]);w.writerows(rows)
 (root/"FINAL_COMPLETE").write_text("complete\n");print(f"[BII] {a.year} {a.aoi} {a.architecture} outputs={len(rows)}",flush=True)

if __name__=="__main__":main()
