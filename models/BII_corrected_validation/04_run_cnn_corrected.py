#!/usr/bin/env python3
"""Corrected simple-CNN screening, frozen selection, and final validation."""
from __future__ import annotations
import argparse, hashlib, itertools, json, os
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import torch
import yaml
import cnn_core as core


def atomic_csv(frame, path):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp.{os.getpid()}")
    frame.to_csv(tmp, index=False); os.replace(tmp, path)


def build_targets(sites, targets):
    ids = sorted(targets.target_id.dropna().astype(str).unique())
    names = ["RA_INVARIANT"] + ids
    Y = np.full((len(sites), len(names)), np.nan, np.float32)
    key = {(str(r.site_id), str(r.study_id)): i for i, r in sites.iterrows()}
    ra = targets.drop_duplicates(["site_id", "study_id"])
    for r in ra.itertuples():
        i = key.get((str(r.site_id), str(r.study_id)))
        if i is not None: Y[i, 0] = getattr(r, "RA_raw", np.nan)
    lookup = {name: j + 1 for j, name in enumerate(ids)}
    for r in targets.itertuples():
        i = key.get((str(r.site_id), str(r.study_id))); j = lookup.get(str(r.target_id))
        if i is not None and j is not None: Y[i, j] = getattr(r, "Cs_unweighted_raw", np.nan)
    return names, Y


def select_configs(metrics):
    screen = metrics[metrics.analysis.eq("DEV_MC") & metrics.test_R2.notna()].copy()
    keys = ["component", "target_id", "model_config"]
    ranked = screen.groupby(keys, as_index=False).agg(
        median_R2=("test_R2", "median"),
        positive_R2_fraction=("test_R2", lambda x: float((x > 0).mean())),
        median_MAE=("test_MAE", "median"), n_splits=("test_R2", "count"))
    ranked = ranked.sort_values(
        ["component", "target_id", "median_R2", "positive_R2_fraction", "median_MAE", "model_config"],
        ascending=[True, True, False, False, True, True])
    selected = ranked.groupby(["component", "target_id"], as_index=False).head(1).copy()
    selected.insert(0, "architecture", "CNN")
    return ranked, selected


def main():
    p = argparse.ArgumentParser(); p.add_argument("--config", required=True); p.add_argument("--device", default="cuda"); a = p.parse_args()
    with open(a.config) as stream: cfg = yaml.safe_load(stream)
    root = Path(cfg["project_root"]); out = root / "outputs_corrected" / "cnn"; cache = root / "cache_corrected" / "cnn"
    out.mkdir(parents=True, exist_ok=True); cache.mkdir(parents=True, exist_ok=True)
    parquet = root / "prepared/lmm_site_predictors.parquet"
    sites = (pd.read_parquet(parquet) if parquet.exists() else pd.read_csv(root / "prepared/lmm_site_predictors.csv")).sort_values("row_index").reset_index(drop=True)
    sites.study_id = sites.study_id.astype(str)
    targets = pd.read_csv(cfg["inputs"]["targets_csv"])
    targets = targets[(targets.observation_year >= cfg["predictors"]["year_min"]) & (targets.observation_year <= cfg["predictors"]["year_max"])]
    names, Y = build_targets(sites, targets); Ylog = core.logit(Y)
    with h5py.File(root / "prepared/cnn_tensors.h5", "r") as h: X = h["X"][:].astype("float32")
    channel_names = json.loads((root / "audit/predictor_channels.json").read_text())
    index = {name: i for i, name in enumerate(channel_names)}
    families = {
        "HHLU": [index[f"HHLU_{x}"] for x in cfg["predictors"]["hhlu_classes"]],
        "HII": [index["HII"]], "WORLDPOP": [index["WORLDPOP"]],
        "GLCLU": [i for name, i in index.items() if name.startswith("GLCLU_")],
    }
    fam_names = list(cfg["predictors"]["families"])
    configs = ["+".join(x) for n in range(1, len(fam_names)+1) for x in itertools.combinations(fam_names, n)]
    manifest = pd.read_csv(root / "validation_design/study_split_manifest.csv", dtype=str)
    registry = pd.read_csv(root / "validation_design/study_registry.csv", dtype=str)
    studies = sites.study_id.to_numpy(); biomes = sites.biome.fillna("Missing").astype(str).to_numpy()
    device = torch.device(a.device)
    if device.type == "cuda" and not torch.cuda.is_available(): raise RuntimeError("CUDA requested but unavailable")

    design_hash = hashlib.sha256((root / "validation_design/study_split_manifest.csv").read_bytes() + Path(a.config).read_bytes()).hexdigest()[:12]
    cache = cache / f"corrected_v1_{design_hash}"; cache.mkdir(parents=True, exist_ok=True)
    def indices(study_set): return np.flatnonzero(np.isin(studies, list(study_set)))
    def run(config, analysis, replicate, train, test, group="", fixed_epochs=None):
        tag = core.safe(f"{analysis}__{replicate}__{group}__{config}__ep{fixed_epochs or 'early'}"); mp = cache / f"{tag}.csv"; pp = cache / f"{tag}_pred.csv"
        old = core.read_csv_safe(mp)
        if not old.empty and not core.read_csv_safe(pp).empty: print(f"[RESUME] {tag}", flush=True); return old
        channels = sorted(sum((families[x] for x in config.split("+")), []))
        fitter = core.fit_predict if fixed_epochs is None else core.fit_predict_fixed_epochs
        arguments = (X, Ylog, studies, train, test, channels, cfg, device, True,
                     int(cfg["validation"]["seed"]) + int(replicate or 0) + sum(map(ord, group)))
        logits, info = fitter(*arguments) if fixed_epochs is None else fitter(*arguments, epochs=fixed_epochs)
        pred = core.sigmoid(logits); mr=[]; pr=[]
        for j, target in enumerate(names):
            component = "RA" if j == 0 else "Cs"; met = core.metrics(Y[test,j], pred[test,j])
            mr.append(dict(architecture="CNN", component=component, target_id=target, model_config=config,
                           analysis=analysis, replicate=replicate, group=group, n_train=len(train),
                           n_studies_train=len(set(studies[train])), n_studies_test=len(set(studies[test])),
                           best_epoch=info["best_epoch"], **met))
            for i in test:
                if np.isfinite(Y[i,j]) and np.isfinite(pred[i,j]):
                    pr.append(dict(site_id=sites.iloc[i].site_id, study_id=studies[i], component=component,
                                   target_id=target, model_config=config, analysis=analysis, replicate=replicate,
                                   group=group, observed=Y[i,j], predicted=pred[i,j]))
        mdf=pd.DataFrame(mr); pdf=pd.DataFrame(pr); atomic_csv(mdf,mp); atomic_csv(pdf,pp); return mdf

    metric_frames=[]
    for split_id in sorted(manifest.loc[manifest.split_type.eq("DEV_MC"), "split_id"].unique()):
        split=manifest[manifest.split_id.eq(split_id)]; train_st=set(split.loc[split.role.eq("train"),"study_id"]); test_st=set(split.loc[split.role.eq("test"),"study_id"])
        rep=int(split_id.rsplit("_",1)[1]); train=indices(train_st); test=indices(test_st)
        for config in configs: metric_frames.append(run(config,"DEV_MC",rep,train,test))
    screen_metrics=pd.concat(metric_frames,ignore_index=True); atomic_csv(screen_metrics,out/"screening_metrics.csv")
    ranked,selected=select_configs(screen_metrics); atomic_csv(ranked,out/"ranked_configurations.csv"); atomic_csv(selected,out/"selected_configurations.csv")
    epoch_table=(screen_metrics.sort_values(["model_config","replicate"]).drop_duplicates(["model_config","replicate"])
                 .groupby("model_config",as_index=False).best_epoch.median())
    epoch_map={r.model_config:max(1,int(round(r.best_epoch))) for r in epoch_table.itertuples()}
    atomic_csv(epoch_table.rename(columns={"best_epoch":"selected_refit_epochs"}),out/"selected_refit_epochs.csv")

    locked=manifest[manifest.split_id.eq("LOCKED_TEST")]; dev_st=set(locked.loc[locked.role.eq("train"),"study_id"]); lock_st=set(locked.loc[locked.role.eq("test"),"study_id"])
    dev=indices(dev_st); locked_idx=indices(lock_st); final_frames=[]
    for config in selected.model_config.unique(): final_frames.append(run(config,"LOCKED_TEST",0,dev,locked_idx,fixed_epochs=epoch_map[config]))
    final=pd.concat(final_frames,ignore_index=True).merge(selected[["component","target_id","model_config"]],on=["component","target_id","model_config"])
    atomic_csv(final,out/"locked_test_metrics.csv")

    biome_frames=[]; excluded=set(map(str,cfg["validation"].get("exclude_biome_labels",[])))
    dev_registry=registry[registry.locked_role.eq("development")]
    for biome in sorted(set(dev_registry.biome)-excluded):
        held_st=set(dev_registry.loc[dev_registry.biome.eq(biome),"study_id"])
        if len(held_st)<int(cfg["validation"]["minimum_test_studies"]): continue
        train_st=dev_st-held_st; train=indices(train_st); test=indices(held_st)
        for config in selected.model_config.unique(): biome_frames.append(run(config,"BIOME_ALL_MINUS_ONE",0,train,test,biome,fixed_epochs=epoch_map[config]))
    biome_all=pd.concat(biome_frames,ignore_index=True) if biome_frames else pd.DataFrame()
    if not biome_all.empty: biome_all=biome_all.merge(selected[["component","target_id","model_config"]],on=["component","target_id","model_config"])
    atomic_csv(biome_all,out/"biome_transfer_metrics.csv")
    pd.concat([final,biome_all],ignore_index=True).to_csv(out/"final_metrics.csv",index=False)
    prediction_files = list(cache.glob("LOCKED_TEST*_pred.csv")) + list(cache.glob("BIOME_ALL_MINUS_ONE*_pred.csv"))
    if prediction_files:
        predictions = pd.concat([core.read_csv_safe(x) for x in prediction_files], ignore_index=True)
        predictions = predictions.merge(selected[["component","target_id","model_config"]],
                                        on=["component","target_id","model_config"])
        atomic_csv(predictions[predictions.analysis.eq("LOCKED_TEST")],out/"locked_test_predictions.csv")
        atomic_csv(predictions[predictions.analysis.eq("BIOME_ALL_MINUS_ONE")],out/"biome_transfer_predictions.csv")
    (out/"CNN_COMPLETE").write_text("complete\n")


if __name__ == "__main__": main()
