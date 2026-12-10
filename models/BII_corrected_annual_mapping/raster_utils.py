from __future__ import annotations
import fcntl,math,os,subprocess,tempfile
from pathlib import Path
import fiona,numpy as np,rasterio
from fiona.transform import transform_geom
from rasterio.enums import Resampling
from rasterio.features import bounds as gb
from rasterio.transform import Affine
from rasterio.windows import Window,from_bounds
from rasterio.warp import reproject,transform_bounds

CHANNELS=["HHLU_agro","HHLU_crop","HHLU_past","HHLU_prim","HHLU_secd","HHLU_urbn","HII","WORLDPOP","GLCLU_tree_prop","GLCLU_tree_height","GLCLU_tall15_prop","GLCLU_gt25_prop","GLCLU_wet_tree_prop","GLCLU_shortveg_prop","GLCLU_water_prop","GLCLU_crop_prop","GLCLU_built_prop"]
def build_vrt(paths,dst):
 dst=Path(dst);dst.parent.mkdir(parents=True,exist_ok=True);paths=[str(x) for x in paths if Path(x).is_file()]
 if not paths:raise FileNotFoundError(f"No inputs for {dst}")
 if len(paths)==1:return paths[0]
 with open(str(dst)+".lock","a+") as lock:
  fcntl.flock(lock.fileno(),fcntl.LOCK_EX)
  if not dst.exists() or dst.stat().st_size==0:
   fd,lst=tempfile.mkstemp(dir=dst.parent,suffix=".txt");os.close(fd);Path(lst).write_text("\n".join(paths)+"\n");tmp=dst.with_name(f".{dst.stem}.{os.getpid()}.tmp.vrt")
   try:subprocess.run(["gdalbuildvrt","-overwrite","-input_file_list",lst,str(tmp)],check=True);os.replace(tmp,dst)
   finally:Path(lst).unlink(missing_ok=True);tmp.unlink(missing_ok=True)
 return str(dst)
def find_hii(root,year):
 root=Path(root);hits=[]
 for pat in (f"hii_{year}-01-01.tif",f"hii-{year}-01-01.tif",f"hii_{year}-01-01.tiff",f"hii-{year}-01-01.tiff"):hits+=list(root.rglob(pat))
 hits=sorted(set(x.resolve() for x in hits if x.is_file()))
 if len(hits)!=1:raise RuntimeError(f"Expected one HII raster for {year}; found {len(hits)}")
 return str(hits[0])
def decode(raw):
 x=raw.astype("float32");valid=np.isfinite(x)&~np.isin(x,[254,255]);terra=(x>=25)&(x<=48);wet=(x>=125)&(x<=148);height=np.zeros_like(x);height[terra]=x[terra]-22;height[wet]=x[wet]-122
 d={"GLCLU_tree_prop":(terra|wet).astype("float32"),"GLCLU_tree_height":height,"GLCLU_tall15_prop":(height>=15).astype("float32"),"GLCLU_gt25_prop":(height>=26).astype("float32"),"GLCLU_wet_tree_prop":wet.astype("float32"),"GLCLU_shortveg_prop":(((x>=0)&(x<=24))|((x>=100)&(x<=124))).astype("float32"),"GLCLU_water_prop":((x>=200)&(x<=207)).astype("float32"),"GLCLU_crop_prop":(x==244).astype("float32"),"GLCLU_built_prop":(x==250).astype("float32")}
 for a in d.values():a[~valid]=np.nan
 return d
def glclu_features(src,dcrs,dtr,w,h):
 left,bottom,right,top=rasterio.transform.array_bounds(h,w,dtr);sb=transform_bounds(dcrs,src.crs,left,bottom,right,top,densify_pts=21);rw=from_bounds(*sb,transform=src.transform);c0=max(0,math.floor(rw.col_off)-2);r0=max(0,math.floor(rw.row_off)-2);c1=min(src.width,math.ceil(rw.col_off+rw.width)+2);r1=min(src.height,math.ceil(rw.row_off+rw.height)+2);win=Window(c0,r0,c1-c0,r1-r0);raw=src.read(1,window=win,masked=True).filled(np.nan).astype("float32");st=src.window_transform(win);out={}
 for name,a in decode(raw).items():
  z=np.full((h,w),np.nan,np.float32);reproject(a,z,src_transform=st,src_crs=src.crs,dst_transform=dtr,dst_crs=dcrs,src_nodata=np.nan,dst_nodata=np.nan,resampling=Resampling.average,init_dest_nodata=True);out[name]=z
 return out
def catalog(cfg,year):
 inp=cfg["inputs"];cache=Path(cfg["mapping"]["predictor_cache"]);d={}
 for x in cfg["predictors"]["hhlu_classes"]:
  p=Path(inp["hhlu_root"])/x/f"luf_global_0.02degree_epsg.4326_{x}_{year}_v2.tif";d[f"HHLU_{x}"]=(str(p),Resampling.average,1.)
 d["HII"]=(find_hii(inp["hii_root"],year),Resampling.average,.01);wp=sorted((Path(inp["worldpop_root"])/str(year)).rglob("*.tif"));d["WORLDPOP"]=(build_vrt(wp,cache/f"worldpop_{year}.vrt"),Resampling.average,1.)
 epochs=sorted(map(int,cfg["predictors"]["glclu_epochs"]));e=min(epochs,key=lambda z:(abs(z-year),z));tiles=sorted(Path(inp["glclu_root"]).rglob(f"{e}_*.tif"));d["__GLCLU_RAW__"]=(build_vrt(tiles,cache/f"glclu_{e}.vrt"),Resampling.nearest,1.);return d
def read_predictors(cfg,year,tr,w,h):
 from rasterio.vrt import WarpedVRT
 cat=catalog(cfg,year);a={}
 for name,(path,resamp,scale) in cat.items():
  if name=="__GLCLU_RAW__":continue
  with rasterio.open(path) as src,WarpedVRT(src,crs=cfg["mapping"]["crs"],transform=tr,width=w,height=h,resampling=resamp,nodata=np.nan,dtype="float32") as vrt:a[name]=vrt.read(1,masked=True).filled(np.nan).astype("float32")*scale
 with rasterio.open(cat["__GLCLU_RAW__"][0]) as src:a.update(glclu_features(src,cfg["mapping"]["crs"],tr,w,h))
 return a
def geometries(path,crs):
 with fiona.open(path) as s:return [transform_geom(s.crs_wkt or s.crs,crs,f["geometry"],precision=-1) for f in s]
def grid(gs,res):
 b=[gb(x) for x in gs];xmin=math.floor(min(x[0] for x in b)/res)*res;ymin=math.floor(min(x[1] for x in b)/res)*res;xmax=math.ceil(max(x[2] for x in b)/res)*res;ymax=math.ceil(max(x[3] for x in b)/res)*res;return Affine(res,0,xmin,0,-res,ymax),int((xmax-xmin)/res),int((ymax-ymin)/res)
