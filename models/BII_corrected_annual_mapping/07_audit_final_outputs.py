#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np,pandas as pd,rasterio,yaml
from affine import Affine
from rasterio.enums import Resampling
from rasterio.features import rasterize
import raster_utils as ru

def main():
 p=argparse.ArgumentParser();p.add_argument("--config",required=True);p.add_argument("--factor",type=int,default=16);p.add_argument("--output-dir");a=p.parse_args();cfg=yaml.safe_load(open(a.config));out=Path(a.output_dir or Path(a.config).resolve().parent/"integrity_audit_v2");out.mkdir(parents=True,exist_ok=True);nodata=float(cfg["mapping"]["nodata"]);rows=[];groups=[];mask_cache={}
 geoms={x:ru.geometries(cfg["aois"][x]["boundary"],cfg["mapping"]["crs"]) for x in ("congo","amazon")}
 for aoi in ("congo","amazon"):
  for arch in ("LMM","CNN"):
   for year in map(int,cfg["mapping"]["years"]):
    root=Path(cfg["aois"][aoi]["output_root"])/arch/str(year)
    if not root.exists():continue
    cm=root/"component_manifest.csv";bm=root/"bii_manifest.csv";records=[]
    if cm.exists():
     q=pd.read_csv(cm)
     for x in q.itertuples():records.append(("component",x.model_scope,x.model_config,x.target_id,Path(x.path)))
    if bm.exists():
     q=pd.read_csv(bm)
     for x in q.itertuples():records.append(("bii",x.model_scope,x.cs_model_config,x.target_id,Path(x.path)))
    start=len(rows)
    for category,scope,config,target,path in records:
     flags=[]
     if not path.exists():
      rows.append(dict(aoi=aoi,architecture=arch,year=year,category=category,model_scope=scope,model_config=config,target_id=target,path=path,status="MISSING_FILE"));continue
     with rasterio.open(path) as src:
      oh=max(1,int(np.ceil(src.height/a.factor)));ow=max(1,int(np.ceil(src.width/a.factor)));data=src.read(1,out_shape=(oh,ow),resampling=Resampling.nearest);tr=src.transform*Affine.scale(src.width/ow,src.height/oh);key=(aoi,oh,ow,tuple(tr))
      if key not in mask_cache:mask_cache[key]=rasterize([(g,1) for g in geoms[aoi]],out_shape=(oh,ow),transform=tr,fill=0,dtype="uint8").astype(bool)
      inside=mask_cache[key];isnodata=data==src.nodata if src.nodata is not None else np.zeros(data.shape,bool);valid=inside&~isnodata&np.isfinite(data);vals=data[valid];coverage=100*valid.sum()/max(1,inside.sum())
      if src.nodata!=nodata:flags.append("NODATA_METADATA")
      if np.any(inside&np.isnan(data)):flags.append("NAN")
      if np.any(inside&np.isinf(data)):flags.append("INF")
      if vals.size and np.any((vals<0)|(vals>1)):flags.append("OUT_OF_RANGE")
      if coverage<99.5:flags.append("COVERAGE_GAP")
      rows.append(dict(aoi=aoi,architecture=arch,year=year,category=category,model_scope=scope,model_config=config,target_id=target,path=str(path),coverage_inside_pct=coverage,sample_valid_inside=int(valid.sum()),sample_nodata_inside=int((inside&isnodata).sum()),sample_nan_inside=int((inside&np.isnan(data)).sum()),sample_inf_inside=int((inside&np.isinf(data)).sum()),sample_min=float(vals.min()) if vals.size else np.nan,sample_max=float(vals.max()) if vals.size else np.nan,status="OK" if not flags else ";".join(flags)))
    rr=rows[start:];groups.append(dict(aoi=aoi,architecture=arch,year=year,final_complete=(root/"FINAL_COMPLETE").exists(),component_manifest_rows=sum(x[0]=="component" for x in records),bii_manifest_rows=sum(x[0]=="bii" for x in records),expected_counts_ok=sum(x[0]=="component" for x in records)==28 and sum(x[0]=="bii" for x in records)==26,delta_files=len(list(root.rglob("DeltaBII*.tif"))),flagged_rasters=sum(x.get("status")!="OK" for x in rr)))
 pd.DataFrame(rows).to_csv(out/"integrity_raster_stats_v2.csv",index=False);pd.DataFrame(groups).to_csv(out/"integrity_group_summary_v2.csv",index=False);print(f"Wrote {out}")

if __name__=="__main__":main()
