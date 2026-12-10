#!/usr/bin/env python3
from __future__ import annotations
import argparse,shutil
from pathlib import Path
import yaml

def main():
 p=argparse.ArgumentParser();p.add_argument("--config",required=True);p.add_argument("--aoi",choices=["congo","amazon"],required=True);p.add_argument("--architecture",choices=["LMM","CNN"],required=True);p.add_argument("--year",type=int,required=True);a=p.parse_args();cfg=yaml.safe_load(open(a.config));root=Path(cfg["aois"][a.aoi]["output_root"])/a.architecture/str(a.year);tiles=Path(cfg["mapping"]["tile_root"])/str(a.year)/a.aoi/a.architecture
 if not (root/"FINAL_COMPLETE").exists():raise RuntimeError(f"Refusing cleanup without FINAL_COMPLETE: {root}")
 expected=Path(cfg["mapping"]["tile_root"]).resolve();resolved=tiles.resolve()
 if expected not in resolved.parents or resolved==expected:raise RuntimeError(f"Unsafe tile path: {resolved}")
 if tiles.exists():shutil.rmtree(tiles)
 print(f"[CLEANUP] removed {tiles}",flush=True)

if __name__=="__main__":main()
