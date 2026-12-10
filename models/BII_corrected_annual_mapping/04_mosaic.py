#!/usr/bin/env python3
from __future__ import annotations
import argparse,csv,json,re,subprocess
from pathlib import Path
import numpy as np,rasterio,yaml
from rasterio.windows import Window
import raster_utils as ru

def safe(x):return re.sub(r"[^A-Za-z0-9_.-]+","_",str(x)).strip("_")
def config_label(x):
 names={"HHLU":"HHLU","HII":"HII","GLCLU":"GLCLU","WORLDPOP":"WorldPop"}
 return "-".join(names.get(z,z) for z in str(x).split("+"))
def component_name(year,arch,scope,config,target):
 prefix=f"{year}_{arch}_{scope}"
 if scope=="selected":prefix+=f"_{config_label(config)}"
 return f"{prefix}_RA.tif" if target=="RA_INVARIANT" else f"{prefix}_Cs_{safe(target)}.tif"

def main():
 p=argparse.ArgumentParser();p.add_argument("--config",required=True);p.add_argument("--aoi",choices=["congo","amazon"],required=True);p.add_argument("--architecture",choices=["LMM","CNN"],required=True);p.add_argument("--year",type=int,required=True);a=p.parse_args();cfg=yaml.safe_load(open(a.config));m=cfg["mapping"];tiles=Path(m["tile_root"])/str(a.year)/a.aoi/a.architecture
 marker=tiles/"MAP_COMPLETE"
 if not marker.exists():raise RuntimeError(f"Missing {marker}")
 expected=json.loads(marker.read_text())["blocks"];files=sorted(tiles.glob("block_*.tif"))
 if len(files)!=expected:raise RuntimeError(f"Expected {expected} blocks but found {len(files)} in {tiles}")
 with rasterio.open(files[0]) as src:bands=[src.descriptions[i] for i in range(src.count)]
 if not all(x and len(x.split("|"))==3 for x in bands):raise RuntimeError("Invalid tile band metadata")
 specs=[tuple(x.split("|",2)) for x in bands];gs=ru.geometries(cfg["aois"][a.aoi]["boundary"],m["crs"]);tr,W,H=ru.grid(gs,float(m["resolution_m"]));root=Path(cfg["aois"][a.aoi]["output_root"])/a.architecture/str(a.year);comp=root/"components";comp.mkdir(parents=True,exist_ok=True);profile={"driver":"GTiff","width":W,"height":H,"count":1,"dtype":"float32","crs":m["crs"],"transform":tr,"nodata":float(m["nodata"]),"compress":m["compress"],"tiled":True,"blockxsize":256,"blockysize":256,"bigtiff":"IF_SAFER","predictor":3};dst={};paths={}
 try:
  for spec in specs:
   scope,config,target=spec;path=comp/component_name(a.year,a.architecture,scope,config,target);paths[spec]=path;dst[spec]=rasterio.open(path,"w",**profile)
  fill=np.full((256,256),float(m["nodata"]),np.float32)
  for out in dst.values():
   for _,win in out.block_windows(1):out.write(fill[:int(win.height),:int(win.width)],1,window=win)
  for f in files:
   q=re.match(r"block_r(\d+)_c(\d+)_h(\d+)_w(\d+)\.tif",f.name)
   if not q:raise RuntimeError(f"Unexpected tile name {f}")
   r,c,h,w=map(int,q.groups());win=Window(c,r,w,h)
   with rasterio.open(f) as src:
    if list(src.descriptions)!=bands:raise RuntimeError(f"Band metadata mismatch: {f}")
    for i,spec in enumerate(specs,1):dst[spec].write(src.read(i),1,window=win)
 finally:
  for out in dst.values():out.close()
 for path in paths.values():subprocess.run(["gdaladdo","-r","average",str(path),"2","4","8","16"],check=True)
 manifest=root/"component_manifest.csv"
 with manifest.open("w",newline="") as f:
  w=csv.writer(f);w.writerow(["year","aoi","architecture","model_scope","model_config","target_id","component","path"])
  for (scope,config,target),path in paths.items():w.writerow([a.year,a.aoi,a.architecture,scope,config,target,"RA" if target=="RA_INVARIANT" else "Cs",path])
 (root/"MOSAIC_COMPLETE").write_text("complete\n");print(f"[MOSAIC] {a.year} {a.aoi} {a.architecture} outputs={len(paths)}",flush=True)

if __name__=="__main__":main()
