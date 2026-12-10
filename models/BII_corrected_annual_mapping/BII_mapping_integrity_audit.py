#!/usr/bin/env python3
from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import yaml
from affine import Affine
from rasterio.enums import Resampling
from rasterio.features import rasterize

import raster_utils as ru


def selected_lookup(cfg, architecture):
    path = (
        Path(cfg["mapping"]["model_output_root"])
        / architecture.lower()
        / "selected_configurations.csv"
    )
    if not path.exists():
        return {}
    table = pd.read_csv(path)
    if not {"target_id", "model_config"}.issubset(table.columns):
        return {}
    return dict(zip(table.target_id.astype(str), table.model_config.astype(str)))


def identify(path, year):
    name = path.name
    if name == f"RA__{year}.tif":
        return "components", "RA_INVARIANT"
    match = re.fullmatch(rf"Cs__(.+)__{year}\.tif", name)
    if match:
        return "components", match.group(1)
    match = re.fullmatch(rf"BII__(.+)__{year}\.tif", name)
    if match:
        return "bii", match.group(1)
    match = re.fullmatch(
        rf"DeltaBII__(.+)__minus__PREDICTS__{year}\.tif", name
    )
    if match:
        return "delta_bii", match.group(1)
    return None, None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--factor", type=int, default=16)
    parser.add_argument("--aoi", choices=["congo", "amazon"])
    parser.add_argument("--architecture", choices=["LMM", "CNN"])
    parser.add_argument("--year", type=int)
    parser.add_argument("--output-dir")
    args = parser.parse_args()

    if args.factor < 1:
        raise ValueError("--factor must be >= 1")

    cfg = yaml.safe_load(open(args.config))
    outdir = Path(args.output_dir or Path(args.config).resolve().parent / "integrity_audit")
    outdir.mkdir(parents=True, exist_ok=True)
    expected_nodata = float(cfg["mapping"]["nodata"])
    years = [args.year] if args.year else list(map(int, cfg["mapping"]["years"]))
    aois = [args.aoi] if args.aoi else ["congo", "amazon"]
    architectures = [args.architecture] if args.architecture else ["LMM", "CNN"]
    selections = {a: selected_lookup(cfg, a) for a in architectures}
    geometry_cache = {
        aoi: ru.geometries(cfg["aois"][aoi]["boundary"], cfg["mapping"]["crs"])
        for aoi in aois
    }
    mask_cache = {}
    rows = []
    groups = []

    for aoi in aois:
        output_root = Path(cfg["aois"][aoi]["output_root"])
        for architecture in architectures:
            for year in years:
                root = output_root / architecture / str(year)
                if not root.exists():
                    continue
                files = []
                counts = {}
                for category in ("components", "bii", "delta_bii"):
                    category_files = sorted((root / category).glob("*.tif"))
                    counts[category] = len(category_files)
                    files.extend(category_files)
                group_start = len(rows)

                for path in files:
                    category, target = identify(path, year)
                    if category is None:
                        continue
                    with rasterio.open(path) as src:
                        out_h = max(1, int(np.ceil(src.height / args.factor)))
                        out_w = max(1, int(np.ceil(src.width / args.factor)))
                        data = src.read(
                            1,
                            out_shape=(out_h, out_w),
                            resampling=Resampling.nearest,
                        )
                        sampled_transform = src.transform * Affine.scale(
                            src.width / out_w, src.height / out_h
                        )
                        key = (
                            aoi,
                            out_h,
                            out_w,
                            tuple(sampled_transform),
                        )
                        if key not in mask_cache:
                            mask_cache[key] = rasterize(
                                [(g, 1) for g in geometry_cache[aoi]],
                                out_shape=(out_h, out_w),
                                transform=sampled_transform,
                                fill=0,
                                dtype="uint8",
                            ).astype(bool)
                        inside = mask_cache[key]
                        nodata = src.nodata
                        if nodata is None:
                            is_nodata = np.zeros(data.shape, dtype=bool)
                        elif np.isnan(nodata):
                            is_nodata = np.isnan(data)
                        else:
                            is_nodata = data == nodata
                        finite = np.isfinite(data)
                        valid = inside & (~is_nodata) & finite
                        values = data[valid]
                        low, high = (-1.0, 1.0) if category == "delta_bii" else (0.0, 1.0)
                        flags = []
                        if nodata != expected_nodata:
                            flags.append("NODATA_METADATA")
                        if np.any(inside & (data <= -1.0e30)):
                            flags.append("FLOAT32_MIN")
                        if np.any(inside & np.isnan(data)):
                            flags.append("NAN")
                        if np.any(inside & np.isinf(data)):
                            flags.append("INF")
                        if values.size and np.any((values < low) | (values > high)):
                            flags.append("OUT_OF_RANGE")
                        coverage = 100.0 * valid.sum() / max(1, inside.sum())
                        if coverage < 99.5:
                            flags.append("COVERAGE_GAP")
                        rows.append(
                            {
                                "aoi": aoi,
                                "architecture": architecture,
                                "year": year,
                                "category": category,
                                "target_id": target,
                                "selected_config": selections[architecture].get(target, ""),
                                "path": str(path),
                                "width": src.width,
                                "height": src.height,
                                "dtype": src.dtypes[0],
                                "nodata": nodata,
                                "sample_factor": args.factor,
                                "inside_sample_pixels": int(inside.sum()),
                                "valid_inside_sample_pixels": int(valid.sum()),
                                "coverage_inside_pct": coverage,
                                "sample_nodata_inside": int((inside & is_nodata).sum()),
                                "sample_nan_inside": int((inside & np.isnan(data)).sum()),
                                "sample_inf_inside": int((inside & np.isinf(data)).sum()),
                                "sample_float32_min_inside": int((inside & (data <= -1.0e30)).sum()),
                                "sample_zero_inside": int((valid & (data == 0)).sum()),
                                "sample_out_of_range": int(
                                    ((values < low) | (values > high)).sum()
                                ) if values.size else 0,
                                "sample_min": float(values.min()) if values.size else np.nan,
                                "sample_max": float(values.max()) if values.size else np.nan,
                                "status": "OK" if not flags else ";".join(flags),
                            }
                        )

                group_rows = rows[group_start:]
                component_coverages = [
                    r["coverage_inside_pct"] for r in group_rows
                    if r["category"] == "components"
                ]
                groups.append(
                    {
                        "aoi": aoi,
                        "architecture": architecture,
                        "year": year,
                        "prediction_complete": (root / "PREDICTION_COMPLETE").exists(),
                        "bii_complete": (root / "BII_COMPLETE").exists(),
                        "component_files": counts["components"],
                        "bii_files": counts["bii"],
                        "delta_files": counts["delta_bii"],
                        "expected_file_counts_ok": (
                            counts["components"] == 14
                            and counts["bii"] == 13
                            and counts["delta_bii"] == 12
                        ),
                        "minimum_component_coverage_pct": (
                            min(component_coverages) if component_coverages else np.nan
                        ),
                        "maximum_component_coverage_pct": (
                            max(component_coverages) if component_coverages else np.nan
                        ),
                        "rasters_with_integrity_flags": sum(
                            r["status"] != "OK" for r in group_rows
                        ),
                    }
                )

    raster_table = pd.DataFrame(rows)
    group_table = pd.DataFrame(groups)
    raster_path = outdir / "integrity_raster_stats.csv"
    group_path = outdir / "integrity_group_summary.csv"
    raster_table.to_csv(raster_path, index=False)
    group_table.to_csv(group_path, index=False)
    print(f"Wrote {raster_path}")
    print(f"Wrote {group_path}")
    if len(group_table):
        print("\nGroup summary")
        print(group_table.to_string(index=False))
    if len(raster_table):
        flagged = raster_table[raster_table.status != "OK"]
        print(f"\nFlagged rasters: {len(flagged)}/{len(raster_table)}")
        if len(flagged):
            print(
                flagged[
                    [
                        "aoi", "architecture", "year", "category", "target_id",
                        "selected_config", "coverage_inside_pct", "status",
                    ]
                ].to_string(index=False)
            )


if __name__ == "__main__":
    main()
