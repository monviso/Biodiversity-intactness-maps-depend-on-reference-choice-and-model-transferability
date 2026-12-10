#!/usr/bin/env python3
"""Prepare harmonized 500 m LMM predictors and 10 km / 500 m CNN tensors.

The script is deliberately resumable. HDF5 rows are marked complete only after
all channels for a site have been written. Re-running skips completed rows.

Both architectures use the same source raster, observation year, local AEQD
projection and 500 m spatial support. The LMM receives one 500 m cell centred
on the observation. The CNN receives a 20 x 20 grid (10 km x 10 km) centred on
the observation. Continuous/fractional layers are area-averaged to 500 m.
"""
from __future__ import annotations
import argparse, json, math, os, re, subprocess, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import rasterio
from pyproj import CRS
from rasterio.transform import from_bounds
from rasterio.vrt import WarpedVRT
from rasterio.enums import Resampling
import yaml

CHANNELS = [
    "HHLU_agro","HHLU_crop","HHLU_past","HHLU_prim","HHLU_secd","HHLU_urbn",
    "HII","WORLDPOP",
    "GLCLU_tree_prop","GLCLU_tree_height","GLCLU_tall15_prop","GLCLU_gt25_prop",
    "GLCLU_wet_tree_prop","GLCLU_shortveg_prop","GLCLU_water_prop",
    "GLCLU_crop_prop","GLCLU_built_prop",
]
GLCLU_FEATURES = CHANNELS[8:]
CFG = None
CATALOG = None

def read_cfg(path):
    with open(path) as f: return yaml.safe_load(f)

def closest_epoch(year, epochs):
    return min(epochs, key=lambda e: (abs(e-int(year)), e))

def bounds_contains(ds, lon, lat):
    if ds.crs is None: return False
    if str(ds.crs).upper() not in ("EPSG:4326", "OGC:CRS84"):
        from rasterio.warp import transform
        x,y=transform("EPSG:4326",ds.crs,[lon],[lat]); x,y=x[0],y[0]
    else: x,y=lon,lat
    b=ds.bounds
    return b.left <= x <= b.right and b.bottom <= y <= b.top

def build_catalog(cfg, required_years):
    inp=cfg["inputs"]
    years=sorted({int(y) for y in required_years})
    hh={}
    for y in years:
        for c in cfg["predictors"]["hhlu_classes"]:
            p=Path(inp["hhlu_root"])/c/f"luf_global_0.02degree_epsg.4326_{c}_{y}_v2.tif"
            hh[(y,c)]=str(p)
    hii = {}

    for y in years:
        hii_root = Path(inp["hii_root"])

        candidates = [
            hii_root / f"hii_{y}-01-01.tif",
            hii_root / f"hii_{y}-01-01.tiff",
            hii_root / f"hii-{y}-01-01.tif",
            hii_root / f"hii-{y}-01-01.tiff",
            hii_root / f"hii_{y}-01-01",
            hii_root / f"hii-{y}-01-01",
        ]

        direct = [p for p in candidates if p.is_file()]

        if direct:
            hii[y] = str(direct[0])

        else:
            directories = [p for p in candidates if p.is_dir()]
            inside = []

            for directory in directories:
                inside.extend(directory.rglob("*.tif"))
                inside.extend(directory.rglob("*.tiff"))

            inside = sorted(set(inside))

            if len(inside) == 1:
                hii[y] = str(inside[0])
            else:
                hii[y] = ""
    vrt_dir=Path(cfg["project_root"])/"cache"/"vrt";vrt_dir.mkdir(parents=True,exist_ok=True)
    def make_vrt(paths,label,year):
        paths=list(map(str,paths));out=vrt_dir/f"{label}_{year}.vrt"
        if not paths:return []
        if len(paths)==1:return indexed(paths)
        if not out.exists():
            listfile=vrt_dir/f"{label}_{year}_inputs.txt";listfile.write_text("\n".join(paths)+"\n")
            subprocess.run(["gdalbuildvrt","-input_file_list",str(listfile),str(out)],check=True)
        return indexed([out])
    def indexed(paths):
        ans=[]
        for p in paths:
            try:
                with rasterio.open(p) as ds:
                    if ds.crs and ds.crs.to_epsg()==4326:
                        b=ds.bounds;ans.append((str(p),(b.left,b.bottom,b.right,b.top)))
                    else:ans.append((str(p),None))
            except Exception:continue
        return ans
    wp={y:make_vrt(sorted((Path(inp["worldpop_root"])/str(y)).glob("*.tif")),"worldpop",y) for y in years}
    required_epochs=sorted({closest_epoch(y,cfg["predictors"]["glclu_epochs"])
                            for y in years})
    gl={}
    for e in required_epochs:
        gl[e]=make_vrt(sorted(Path(inp["glclu_root"]).glob(f"{e}_*.tif")),"glclu",e)
    return {"hhlu":hh,"hii":hii,"worldpop":wp,"glclu":gl}

def validate_catalog(cat, cfg):
    missing=[]
    for k,p in cat["hhlu"].items():
        if not Path(p).exists(): missing.append(f"HHLU {k}: {p}")
    for y,p in cat["hii"].items():
        if not Path(p).exists(): missing.append(f"HII {y}: {p}")
    for y,p in cat["worldpop"].items():
        if not p: missing.append(f"WorldPop {y}: no TIFFs")
    for y,p in cat["glclu"].items():
        if not p: missing.append(f"GLCLU {y}: no TIFFs")
    if missing:
        Path(cfg["project_root"],"audit").mkdir(parents=True,exist_ok=True)
        Path(cfg["project_root"],"audit","missing_predictor_files.txt").write_text("\n".join(missing))
        raise RuntimeError(f"Predictor catalog has {len(missing)} missing entries; see audit/missing_predictor_files.txt")

def find_covering(paths, lon, lat):
    for item in paths:
        p,bounds=(item if isinstance(item,(tuple,list)) else (item,None))
        if bounds is not None:
            left,bottom,right,top=bounds
            if left<=lon<=right and bottom<=lat<=top:return p
            continue
        try:
            with rasterio.open(p) as ds:
                if bounds_contains(ds,lon,lat): return p
        except Exception: continue
    return None

def sample_point(path, lon, lat, scale=1.0):
    if not path: return np.nan
    try:
        with rasterio.open(path) as ds:
            if ds.crs and ds.crs.to_epsg()!=4326:
                from rasterio.warp import transform
                x,y=transform("EPSG:4326",ds.crs,[lon],[lat]); xy=(x[0],y[0])
            else: xy=(lon,lat)
            v=next(ds.sample([xy],masked=True))[0]
            return np.nan if np.ma.is_masked(v) else float(v)*scale
    except Exception: return np.nan

def local_grid(lat,lon,n,res):
    crs=CRS.from_proj4(f"+proj=aeqd +lat_0={lat:.10f} +lon_0={lon:.10f} +datum=WGS84 +units=m +no_defs")
    half=n*res/2
    tr=from_bounds(-half,-half,half,half,n,n)
    return crs,tr

def warp_band(path,lat,lon,n,res,resampling,scale=1.0):
    out=np.full((n,n),np.nan,np.float32)
    if not path: return out
    crs,tr=local_grid(lat,lon,n,res)
    try:
        with rasterio.open(path) as src:
            with WarpedVRT(src,crs=crs,transform=tr,width=n,height=n,
                           resampling=resampling,nodata=np.nan,dtype="float32") as vrt:
                a=vrt.read(1,masked=True).filled(np.nan).astype(np.float32)
                a*=scale
                return a
    except Exception: return out

def decode_glclu(raw):
    x=raw.astype(np.float32); valid=np.isfinite(x)&~np.isin(x,[254,255])
    terra_tree=(x>=25)&(x<=48); wet_tree=(x>=125)&(x<=148); tree=terra_tree|wet_tree
    height=np.zeros_like(x,np.float32)
    height[terra_tree]=x[terra_tree]-22
    height[wet_tree]=x[wet_tree]-122
    arrays={
      "GLCLU_tree_prop":tree.astype(np.float32),
      "GLCLU_tree_height":height,
      "GLCLU_tall15_prop":(height>=15).astype(np.float32),
      "GLCLU_gt25_prop":(height>=26).astype(np.float32),
      "GLCLU_wet_tree_prop":wet_tree.astype(np.float32),
      "GLCLU_shortveg_prop":(((x>=0)&(x<=24))|((x>=100)&(x<=124))).astype(np.float32),
      "GLCLU_water_prop":((x>=200)&(x<=207)).astype(np.float32),
      "GLCLU_crop_prop":(x==244).astype(np.float32),
      "GLCLU_built_prop":(x==250).astype(np.float32),
    }
    for k in arrays: arrays[k][~valid]=np.nan
    return arrays

def glclu_native_patch(path,lat,lon,size_m=10000,res_m=30):
    n=int(math.ceil(size_m/res_m)); crs,tr=local_grid(lat,lon,n,res_m)
    try:
        with rasterio.open(path) as src:
            with WarpedVRT(src,crs=crs,transform=tr,width=n,height=n,
                           resampling=Resampling.nearest,nodata=255) as vrt:
                return vrt.read(1).astype(np.float32),crs,tr
    except Exception:
        return np.full((n,n),255,np.float32),crs,tr

def aggregate_decoded(decoded,src_crs,src_tr,lat,lon,n,res):
    from rasterio.warp import reproject
    dst_crs,dst_tr=local_grid(lat,lon,n,res); out={}
    for k,a in decoded.items():
        z=np.full((n,n),np.nan,np.float32)
        reproject(a,z,src_transform=src_tr,src_crs=src_crs,
                  dst_transform=dst_tr,dst_crs=dst_crs,
                  src_nodata=np.nan,dst_nodata=np.nan,resampling=Resampling.average)
        out[k]=z
    return out

def process_site(args):
    i,row=args; lat=float(row["latitude"]); lon=float(row["longitude"]); y=int(row["observation_year"])
    n=int(CFG["spatial"]["cnn_pixels"]); res=int(CFG["spatial"]["cnn_resolution_m"])
    X=np.full((len(CHANNELS),n,n),np.nan,np.float32); lmm={}
    for j,c in enumerate(CFG["predictors"]["hhlu_classes"]):
        p=CATALOG["hhlu"][(y,c)]
        # HHLU layers are class fractions, so average rather than nearest
        # resampling preserves their meaning at 500 m support.
        X[j]=warp_band(p,lat,lon,n,res,Resampling.average)
        lmm[f"HHLU_{c}"]=float(
            warp_band(p,lat,lon,1,res,Resampling.average)[0,0]
        )
    hp=CATALOG["hii"][y]
    X[6]=warp_band(hp,lat,lon,n,res,Resampling.average,scale=.01)
    lmm["HII"]=float(
        warp_band(hp,lat,lon,1,res,Resampling.average,scale=.01)[0,0]
    )
    wp=find_covering(CATALOG["worldpop"][y],lon,lat)
    # Input WorldPop values are density, for which the area-average is the
    # appropriate 500 m summary.
    X[7]=warp_band(wp,lat,lon,n,res,Resampling.average)
    lmm["WORLDPOP"]=float(
        warp_band(wp,lat,lon,1,res,Resampling.average)[0,0]
    )
    epoch=closest_epoch(y,CFG["predictors"]["glclu_epochs"])
    gp=find_covering(CATALOG["glclu"][epoch],lon,lat)
    raw,gcrs,gtr=glclu_native_patch(gp,lat,lon)
    dec=decode_glclu(raw); agg=aggregate_decoded(dec,gcrs,gtr,lat,lon,n,res)
    for j,k in enumerate(GLCLU_FEATURES,start=8): X[j]=agg[k]
    # A 20 x 20 CNN grid has no unique centre cell: the observation falls at
    # the junction of its four central cells. Build a separate 1 x 1 cell that
    # is exactly centred on the observation for the LMM.
    focal=aggregate_decoded(dec,gcrs,gtr,lat,lon,1,res)
    for k in GLCLU_FEATURES: lmm[k]=float(focal[k][0,0])
    valid=np.isfinite(X).mean(axis=(1,2)).astype(np.float32)
    return i,X,valid,lmm,{
        "worldpop_file":wp,
        "glclu_file":gp,
        "glclu_epoch":epoch,
        "support_m":res,
        "cnn_pixels":n,
        "lmm_grid":"1x1_cell_centred_on_site",
        "cnn_grid":f"{n}x{n}_cells_centred_on_site",
    }

def init_worker(cfg,cat):
    global CFG,CATALOG; CFG=cfg; CATALOG=cat

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--config",required=True); ap.add_argument("--workers",type=int,default=8)
    a=ap.parse_args(); cfg=read_cfg(a.config); root=Path(cfg["project_root"])
    for d in ("cache","prepared","audit","outputs/lmm","outputs/cnn","outputs/summary","logs"):
        (root/d).mkdir(parents=True,exist_ok=True)
    sites=pd.read_csv(cfg["inputs"]["sites_csv"])
    req=["site_id","study_id","latitude","longitude","observation_year","biome"]
    miss=[x for x in req if x not in sites.columns]
    if miss: raise ValueError(f"sites_csv missing {miss}")
    sites=sites[(sites.observation_year>=cfg["predictors"]["year_min"])&(sites.observation_year<=cfg["predictors"]["year_max"])].copy()
    sites=sites.drop_duplicates(["site_id","study_id"]).reset_index(drop=True)
    required_years=sorted(sites["observation_year"].dropna().astype(int).unique().tolist())
    print("[CATALOG] Required observation years: " +
          ", ".join(map(str,required_years)),flush=True)
    cat=build_catalog(cfg,required_years); validate_catalog(cat,cfg)
    (root/"audit"/"predictor_channels.json").write_text(json.dumps(CHANNELS,indent=2))
    h5p=root/"prepared"/"cnn_tensors.h5"; n=len(sites); shape=(n,len(CHANNELS),cfg["spatial"]["cnn_pixels"],cfg["spatial"]["cnn_pixels"])
    with h5py.File(h5p,"a") as h:
        if "X" not in h:
            h.create_dataset("X",shape=shape,dtype="float32",chunks=(1,len(CHANNELS),shape[2],shape[3]),compression="gzip",compression_opts=2,fillvalue=np.nan)
            h.create_dataset("channel_valid_fraction",shape=(n,len(CHANNELS)),dtype="float32")
            h.create_dataset("complete",shape=(n,),dtype="uint8",fillvalue=0)
            h.create_dataset("site_id",data=np.asarray(sites.site_id.astype(str),dtype=h5py.string_dtype()))
            h.attrs["spatial_support_m"] = int(cfg["spatial"]["cnn_resolution_m"])
            h.attrs["cnn_pixels"] = int(cfg["spatial"]["cnn_pixels"])
            h.attrs["cnn_context_km"] = float(cfg["spatial"]["cnn_context_km"])
            h.attrs["resampling_HHLU"] = "average"
            h.attrs["resampling_HII"] = "average"
            h.attrs["resampling_WORLDPOP"] = "average"
            h.attrs["resampling_GLCLU"] = "decode_native_then_average"
            h.attrs["lmm_support"] = "one 500 m cell centred on observation"
        if h["X"].shape!=shape: raise RuntimeError("Existing tensor shape differs; move prepared/cnn_tensors.h5 before rebuilding")
        expected_attrs={"spatial_support_m":int(cfg["spatial"]["cnn_resolution_m"]),
                        "resampling_HHLU":"average","resampling_HII":"average",
                        "resampling_WORLDPOP":"average","resampling_GLCLU":"decode_native_then_average"}
        wrong={k:(h.attrs.get(k),v) for k,v in expected_attrs.items() if h.attrs.get(k)!=v}
        if wrong:
            raise RuntimeError(f"Existing tensor is not the harmonized preparation: {wrong}. Use a new project_root or archive the old prepared/cache directories before rebuilding.")
        todo=np.where(h["complete"][:]==0)[0].tolist()
        lmm_progress=root/"cache"/"lmm_predictor_progress.parquet"
        audit_progress=root/"cache"/"raster_assignment_progress.parquet"
        lmm_rows=(pd.read_parquet(lmm_progress).to_dict("records")
                  if lmm_progress.exists() else [])
        audit_rows=(pd.read_parquet(audit_progress).to_dict("records")
                    if audit_progress.exists() else [])
        chunk=int(cfg["preparation"]["site_chunk_size"])
        for start in range(0,len(todo),chunk):
            ids=todo[start:start+chunk]; payload=[(i,sites.iloc[i].to_dict()) for i in ids]
            with ProcessPoolExecutor(max_workers=a.workers,initializer=init_worker,initargs=(cfg,cat)) as ex:
                for i,X,v,lm,au in ex.map(process_site,payload,chunksize=1):
                    h["X"][i]=X; h["channel_valid_fraction"][i]=v; h["complete"][i]=1
                    lm.update({"row_index":i,"site_id":sites.iloc[i].site_id,"study_id":sites.iloc[i].study_id})
                    au.update({"row_index":i,"site_id":sites.iloc[i].site_id,"study_id":sites.iloc[i].study_id})
                    lmm_rows.append(lm); audit_rows.append(au)
            h.flush()
            pd.DataFrame(lmm_rows).drop_duplicates("row_index",keep="last").to_parquet(lmm_progress,index=False)
            pd.DataFrame(audit_rows).drop_duplicates("row_index",keep="last").to_parquet(audit_progress,index=False)
            print(f"[PREP] {min(start+chunk,len(todo))}/{len(todo)} pending sites completed",flush=True)
    # Rebuild LMM table from existing progress plus any previous final table.
    prog=pd.read_parquet(root/"cache"/"lmm_predictor_progress.parquet")
    if (root/"prepared"/"lmm_site_predictors.parquet").exists():
        prog=pd.concat([pd.read_parquet(root/"prepared"/"lmm_site_predictors.parquet"),prog],ignore_index=True)
    keys=["row_index","site_id","study_id"]
    prog=prog.sort_values("row_index").drop_duplicates("row_index",keep="last")
    prog=prog[keys + [c for c in CHANNELS if c in prog.columns]]
    base=sites.reset_index(names="row_index")
    final=base.merge(prog,on=["row_index","site_id","study_id"],how="left",suffixes=("","_new"))
    for c in CHANNELS:
        if c+"_new" in final: final[c]=final[c+"_new"].combine_first(final.get(c))
    final.to_parquet(root/"prepared"/"lmm_site_predictors.parquet",index=False)
    final.to_csv(root/"prepared"/"lmm_site_predictors.csv",index=False)
    if len(final)!=n: raise RuntimeError("Prepared LMM table row count mismatch")
    Path(root/"prepared"/"PREP_COMPLETE").write_text(f"n_sites={n}\nchannels={len(CHANNELS)}\n")
    print("[PREP COMPLETE]",root/"prepared")
if __name__=="__main__": main()
