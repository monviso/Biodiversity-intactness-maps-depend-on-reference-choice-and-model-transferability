#!/usr/bin/env python3
"""Create one immutable study-level design shared by the LMM and CNN."""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import yaml


def choose_holdout(counts, target, tolerance, seed, forbidden=frozenset()):
    counts = counts[~counts.index.isin(forbidden)]
    total = counts.sum()
    best = None
    for attempt in range(5000):
        shuffled = counts.sample(frac=1, random_state=seed + attempt)
        cumulative = shuffled.cumsum() / total
        position = int(np.argmin(np.abs(cumulative.to_numpy() - target)))
        held = tuple(sorted(shuffled.index[: position + 1]))
        fraction = float(counts.loc[list(held)].sum() / total)
        candidate = (abs(fraction - target), held, fraction)
        if best is None or candidate[0] < best[0]:
            best = candidate
        if candidate[0] <= tolerance:
            return held, fraction
    return best[1], best[2]


def study_biome(frame):
    result = {}
    for study, group in frame.groupby("study_id"):
        labels = sorted(set(group.biome.dropna().astype(str)) - {""})
        result[str(study)] = labels[0] if len(labels) == 1 else (
            "Missing" if not labels else "MULTIPLE"
        )
    return result


def choose_locked(counts, availability, target, tolerance, seed, min_obs, min_studies):
    """Choose a study holdout with usable observations for every eligible output."""
    total = counts.sum(); best = None
    eligible_outputs = [c for c in availability.columns
                        if availability[c].sum() >= 2 * min_obs
                        and (availability[c] > 0).sum() >= 2 * min_studies]
    for attempt in range(10000):
        shuffled = counts.sample(frac=1, random_state=seed + attempt)
        cumulative = shuffled.cumsum() / total
        position = int(np.argmin(np.abs(cumulative.to_numpy() - target)))
        held = tuple(sorted(shuffled.index[:position + 1])); fraction = float(counts.loc[list(held)].sum()/total)
        a = availability.loc[list(held), eligible_outputs]
        valid = bool((a.sum(axis=0) >= min_obs).all() and ((a > 0).sum(axis=0) >= min_studies).all())
        candidate = (0 if valid else 1, abs(fraction-target), held, fraction)
        if best is None or candidate[:2] < best[:2]: best = candidate
        if valid and abs(fraction-target) <= tolerance: return held, fraction
    if best[0] != 0:
        raise RuntimeError("Could not construct a locked study set with adequate coverage for every response")
    return best[2], best[3]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    with open(args.config) as stream:
        cfg = yaml.safe_load(stream)
    root = Path(cfg["project_root"])
    prepared = root / "prepared"
    output = root / "validation_design"
    output.mkdir(parents=True, exist_ok=True)
    parquet = prepared / "lmm_site_predictors.parquet"
    sites = pd.read_parquet(parquet) if parquet.exists() else pd.read_csv(prepared / "lmm_site_predictors.csv")
    sites["study_id"] = sites.study_id.astype(str)
    counts = sites.study_id.value_counts().sort_index()
    biome = study_biome(sites)
    vc = cfg["validation"]
    targets = pd.read_csv(cfg["inputs"]["targets_csv"])
    targets["study_id"] = targets.study_id.astype(str)
    targets = targets[(targets.observation_year >= cfg["predictors"]["year_min"]) &
                      (targets.observation_year <= cfg["predictors"]["year_max"])]
    ra = targets[np.isfinite(pd.to_numeric(targets.RA_raw, errors="coerce"))].drop_duplicates(["site_id","study_id"])[["study_id"]].assign(output="RA_INVARIANT")
    cs = targets[np.isfinite(pd.to_numeric(targets.Cs_unweighted_raw, errors="coerce"))][["study_id","target_id"]].rename(columns={"target_id":"output"})
    availability = pd.concat([ra,cs]).groupby(["study_id","output"]).size().unstack(fill_value=0)
    availability = availability.reindex(counts.index, fill_value=0)
    locked, locked_fraction = choose_locked(
        counts, availability, float(vc["locked_observation_fraction"]),
        float(vc["locked_fraction_tolerance"]), int(vc["seed"]),
        int(vc["minimum_test_observations"]), int(vc["minimum_test_studies"])
    )
    locked = set(locked)
    development_counts = counts[~counts.index.isin(locked)]
    rows = []
    for study in counts.index:
        rows.append({"split_type": "LOCKED", "split_id": "LOCKED_TEST",
                     "study_id": study, "role": "test" if study in locked else "train"})
    signatures = set()
    for repeat in range(1, int(vc["monte_carlo_repeats"]) + 1):
        for offset in range(1000):
            held, fraction = choose_holdout(
                development_counts,
                (float(vc["holdout_observation_min"]) + float(vc["holdout_observation_max"])) / 2,
                (float(vc["holdout_observation_max"]) - float(vc["holdout_observation_min"])) / 2,
                int(vc["seed"]) + repeat * 1009 + offset,
            )
            signature = "|".join(held)
            if signature not in signatures:
                signatures.add(signature)
                break
        held = set(held)
        split_id = f"DEV_MC_{repeat:02d}"
        for study in development_counts.index:
            rows.append({"split_type": "DEV_MC", "split_id": split_id,
                         "study_id": study, "role": "test" if study in held else "train"})
    registry = pd.DataFrame({
        "study_id": counts.index,
        "n_observations": counts.values,
        "biome": [biome[x] for x in counts.index],
        "locked_role": ["test" if x in locked else "development" for x in counts.index],
    })
    manifest = pd.DataFrame(rows)
    manifest.to_csv(output / "study_split_manifest.csv", index=False)
    registry.to_csv(output / "study_registry.csv", index=False)
    summary = pd.DataFrame([{
        "seed": vc["seed"], "n_studies": len(counts),
        "n_locked_studies": len(locked), "locked_observation_fraction": locked_fraction,
        "n_development_studies": len(development_counts),
        "monte_carlo_repeats": vc["monte_carlo_repeats"],
    }])
    summary.to_csv(output / "validation_design_summary.csv", index=False)
    (output / "DESIGN_COMPLETE").write_text("complete\n")
    print(summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
