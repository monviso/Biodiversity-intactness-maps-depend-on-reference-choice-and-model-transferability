#!/usr/bin/env python3
"""Multi-output CNN screening for RA and all Cs reference scenarios.

Key properties
--------------
* One CNN jointly predicts invariant RA and every Cs scenario using a masked loss.
* Complete studies are held out for Monte Carlo evaluation.
* Biome all-minus-one and only-one transfer tests are supported.
* The prepared tensor is loaded into RAM once to avoid random HDF5 I/O starving
  the GPU, especially for the nine-channel GLCLU family.
* Every task is cached atomically. Empty/corrupt cache files are recomputed.
* A cumulative metrics checkpoint is written after every configuration.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import random
import re
import shutil
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import torch
import yaml
from pandas.errors import EmptyDataError
from torch import nn
from torch.utils.data import DataLoader, Dataset


METRIC_COLUMNS = [
    "architecture", "component", "target_id", "model_config", "analysis",
    "replicate", "group", "n_train", "n_studies_train", "n_studies_test",
    "best_epoch", "n_test", "test_R2", "test_RMSE", "test_MAE",
    "test_bias", "test_cor",
]

PREDICTION_COLUMNS = [
    "site_id", "study_id", "component", "target_id", "model_config",
    "analysis", "replicate", "group", "observed", "predicted",
]


def cfgread(path):
    with open(path, "r", encoding="utf-8") as stream:
        return yaml.safe_load(stream)


def safe(value):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value))


def logit(values):
    clipped = np.clip(values, 1e-4, 1 - 1e-4)
    return np.log(clipped / (1 - clipped))


def sigmoid(values):
    values = np.clip(values, -40, 40)
    return 1 / (1 + np.exp(-values))


def metrics(observed, predicted):
    keep = np.isfinite(observed) & np.isfinite(predicted)
    observed = observed[keep]
    predicted = predicted[keep]

    if len(observed) < 3 or np.std(observed) == 0:
        return {
            "n_test": len(observed),
            "test_R2": np.nan,
            "test_RMSE": np.nan,
            "test_MAE": np.nan,
            "test_bias": np.nan,
            "test_cor": np.nan,
        }

    return {
        "n_test": len(observed),
        "test_R2": 1 - np.sum((observed - predicted) ** 2)
        / np.sum((observed - observed.mean()) ** 2),
        "test_RMSE": np.sqrt(np.mean((observed - predicted) ** 2)),
        "test_MAE": np.mean(np.abs(observed - predicted)),
        "test_bias": np.mean(predicted - observed),
        "test_cor": np.corrcoef(observed, predicted)[0, 1],
    }


def read_csv_safe(path):
    """Return an empty frame for absent, zero-byte, or malformed CSV caches."""
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path)
    except (EmptyDataError, pd.errors.ParserError, UnicodeDecodeError, OSError):
        return pd.DataFrame()


def atomic_to_csv(frame, path, columns=None):
    """Write a CSV through a temporary file and atomically replace the target."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")

    output = frame
    if output.empty and columns is not None:
        output = pd.DataFrame(columns=columns)

    output.to_csv(temporary, index=False)
    os.replace(temporary, path)


def combine_prediction_caches(cache, destination):
    """Combine prediction caches without holding all predictions in memory."""
    destination = Path(destination)
    temporary = destination.with_name(destination.name + f".tmp.{os.getpid()}")
    prediction_files = sorted(Path(cache).glob("*_pred.csv"))
    wrote_header = False

    with open(temporary, "wb") as output:
        for path in prediction_files:
            if path.stat().st_size == 0:
                continue

            with open(path, "rb") as source:
                header = source.readline()
                if not header:
                    continue
                body = source.read()
                if not body.strip():
                    continue
                if not wrote_header:
                    output.write(header)
                    wrote_header = True
                output.write(body)

        if not wrote_header:
            output.write((",".join(PREDICTION_COLUMNS) + "\n").encode("utf-8"))

    os.replace(temporary, destination)


class TensorSet(Dataset):
    def __init__(
        self,
        X,
        indices,
        Y,
        studies,
        study_map,
        channels,
        mean,
        sd,
    ):
        self.X = X
        self.idx = np.asarray(indices, dtype=np.int64)
        self.Y = Y
        self.studies = studies
        self.study_map = study_map
        self.channels = np.asarray(channels, dtype=np.int64)
        self.mean = mean[:, None, None]
        self.sd = sd[:, None, None]

    def __len__(self):
        return len(self.idx)

    def __getitem__(self, position):
        i = int(self.idx[position])
        x = self.X[i, self.channels].astype("float32", copy=True)
        valid = np.isfinite(x).astype("float32")
        x = np.nan_to_num(
            (x - self.mean) / self.sd,
            nan=0.0,
            posinf=0.0,
            neginf=0.0,
        )
        x = np.concatenate([x, valid], axis=0)

        y = self.Y[i]
        mask = np.isfinite(y).astype("float32")
        y = np.nan_to_num(y, nan=0.0).astype("float32")

        return (
            torch.from_numpy(x),
            torch.tensor(
                self.study_map.get(self.studies[i], 0), dtype=torch.long
            ),
            torch.from_numpy(y),
            torch.from_numpy(mask),
            torch.tensor(i, dtype=torch.long),
        )


class Net(nn.Module):
    def __init__(self, nch, nout, nstud, ccfg, use_study):
        super().__init__()
        hidden = int(ccfg["hidden_channels"])
        self.use_study = use_study

        self.conv = nn.Sequential(
            nn.Conv2d(nch * 2, hidden, 3, padding=1),
            nn.BatchNorm2d(hidden),
            nn.ReLU(),
            nn.MaxPool2d(2),
            nn.Conv2d(hidden, hidden * 2, 3, padding=1),
            nn.BatchNorm2d(hidden * 2),
            nn.ReLU(),
            nn.MaxPool2d(2),
            nn.Conv2d(hidden * 2, hidden * 2, 3, padding=1),
            nn.ReLU(),
            nn.AdaptiveAvgPool2d(1),
        )

        embedding_dim = int(ccfg["study_embedding_dim"])
        self.emb = nn.Embedding(
            max(1, nstud + 1), embedding_dim, padding_idx=0
        )
        self.head = nn.Sequential(
            nn.Linear(
                hidden * 2 + (embedding_dim if use_study else 0), hidden * 2
            ),
            nn.ReLU(),
            nn.Dropout(float(ccfg["dropout"])),
            nn.Linear(hidden * 2, nout),
        )

        with torch.no_grad():
            self.emb.weight[0].zero_()

    def forward(self, x, study):
        features = self.conv(x).flatten(1)
        if self.use_study:
            features = torch.cat([features, self.emb(study)], dim=1)
        return self.head(features)


def channel_stats(X, idx, channels, max_sites=2048, seed=42):
    """Estimate training-only normalization using many pixels but bounded I/O."""
    idx = np.unique(np.asarray(idx, dtype=np.int64))

    if len(idx) > max_sites:
        rng = np.random.default_rng(seed)
        idx = np.sort(rng.choice(idx, size=max_sites, replace=False))

    print(
        f"[NORMALIZATION] sites={len(idx)} channels={len(channels)}",
        flush=True,
    )

    values = X[idx][:, channels].astype("float64")
    finite = np.isfinite(values)
    sums = np.nansum(values, axis=(0, 2, 3))
    sum_squares = np.nansum(values * values, axis=(0, 2, 3))
    counts = finite.sum(axis=(0, 2, 3))

    mean = np.divide(
        sums, counts, out=np.zeros_like(sums), where=counts > 0
    )
    variance = (
        np.divide(
            sum_squares,
            counts,
            out=np.ones_like(sum_squares),
            where=counts > 0,
        )
        - mean**2
    )
    sd = np.sqrt(np.maximum(variance, 1e-6))

    print("[NORMALIZATION] complete", flush=True)
    return mean.astype("float32"), sd.astype("float32")


def fit_predict(
    X,
    Y,
    studies,
    train_idx,
    test_idx,
    channels,
    cfg,
    device,
    use_study,
    seed,
):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if device.type == "cuda":
        torch.cuda.manual_seed_all(seed)

    train_studies = sorted(set(studies[train_idx]))
    rng = np.random.default_rng(seed)
    shuffled_studies = np.asarray(train_studies)
    rng.shuffle(shuffled_studies)
    n_validation = max(1, int(0.1 * len(shuffled_studies)))
    validation_studies = set(shuffled_studies[:n_validation])

    inner_validation = np.asarray(
        [i for i in train_idx if studies[i] in validation_studies],
        dtype=np.int64,
    )
    inner_train = np.asarray(
        [i for i in train_idx if studies[i] not in validation_studies],
        dtype=np.int64,
    )

    if len(inner_train) < 50:
        inner_train = np.asarray(train_idx, dtype=np.int64)
        inner_validation = np.asarray([], dtype=np.int64)

    # Normalisation and the study lookup are estimated from the inner-training
    # observations only. Inner-validation and outer-test studies therefore
    # cannot influence preprocessing or study effects.
    inner_train_studies = sorted(set(studies[inner_train]))
    study_map = {study: i + 1 for i, study in enumerate(inner_train_studies)}
    mean, sd = channel_stats(
        X=X,
        idx=inner_train,
        channels=channels,
        max_sites=int(cfg["cnn"].get("normalization_max_sites", 2048)),
        seed=seed,
    )

    dataset_arguments = {
        "X": X,
        "Y": Y,
        "studies": studies,
        "study_map": study_map,
        "channels": channels,
        "mean": mean,
        "sd": sd,
    }

    batch_size = int(cfg["cnn"]["batch_size"])
    workers = int(cfg["cnn"]["workers"])
    loader_options = {
        "batch_size": batch_size,
        "num_workers": workers,
        "pin_memory": device.type == "cuda",
        "persistent_workers": workers > 0,
    }

    training_loader = DataLoader(
        TensorSet(indices=inner_train, **dataset_arguments),
        shuffle=True,
        **loader_options,
    )

    validation_loader = None
    if len(inner_validation):
        validation_loader = DataLoader(
            TensorSet(indices=inner_validation, **dataset_arguments),
            shuffle=False,
            **loader_options,
        )

    model = Net(
        len(channels),
        Y.shape[1],
        len(study_map),
        cfg["cnn"],
        use_study,
    ).to(device)

    optimizer = torch.optim.AdamW(
        model.parameters(),
        lr=float(cfg["cnn"]["learning_rate"]),
        weight_decay=float(cfg["cnn"]["weight_decay"]),
    )

    best_state = None
    best_loss = np.inf
    bad_epochs = 0
    best_epoch = 1
    maximum_epochs = int(cfg["cnn"]["max_epochs"])
    patience = int(cfg["cnn"]["patience"])

    for epoch in range(1, maximum_epochs + 1):
        model.train()
        for x, study, y, mask, _ in training_loader:
            x = x.to(device, non_blocking=True)
            study = study.to(device, non_blocking=True)
            y = y.to(device, non_blocking=True)
            mask = mask.to(device, non_blocking=True)

            prediction = model(x, study)
            loss = (
                nn.functional.smooth_l1_loss(
                    prediction, y, reduction="none"
                )
                * mask
            ).sum() / mask.sum().clamp_min(1)

            if use_study:
                loss = loss + float(cfg["cnn"]["study_embedding_l2"]) * (
                    model.emb.weight[1:].pow(2).mean()
                )

            optimizer.zero_grad(set_to_none=True)
            loss.backward()
            optimizer.step()

        if validation_loader is not None:
            model.eval()
            total_loss = 0.0
            denominator = 0.0

            with torch.no_grad():
                for x, _, y, mask, _ in validation_loader:
                    x = x.to(device, non_blocking=True)
                    y = y.to(device, non_blocking=True)
                    mask = mask.to(device, non_blocking=True)
                    study = torch.zeros(
                        len(x), dtype=torch.long, device=device
                    )
                    prediction = model(x, study)
                    total_loss += (
                        nn.functional.smooth_l1_loss(
                            prediction, y, reduction="none"
                        )
                        * mask
                    ).sum().item()
                    denominator += mask.sum().item()

            validation_loss = total_loss / max(1.0, denominator)

            if validation_loss < best_loss - 1e-5:
                best_loss = validation_loss
                best_state = {
                    key: value.detach().cpu().clone()
                    for key, value in model.state_dict().items()
                }
                best_epoch = epoch
                bad_epochs = 0
            else:
                bad_epochs += 1

            if bad_epochs >= patience:
                break

    if best_state is not None:
        model.load_state_dict(best_state)

    test_dataset = TensorSet(
        X=X,
        indices=test_idx,
        Y=Y,
        studies=studies,
        study_map={},
        channels=channels,
        mean=mean,
        sd=sd,
    )
    test_loader = DataLoader(
        test_dataset,
        shuffle=False,
        **loader_options,
    )

    predictions = np.full(
        (len(studies), Y.shape[1]), np.nan, dtype=np.float32
    )
    model.eval()

    with torch.no_grad():
        for x, _, _, _, row_indices in test_loader:
            x = x.to(device, non_blocking=True)
            study = torch.zeros(len(x), dtype=torch.long, device=device)
            output = model(x, study).cpu().numpy()
            predictions[row_indices.numpy()] = output

    del training_loader, validation_loader, test_loader, model, optimizer
    if device.type == "cuda":
        torch.cuda.empty_cache()

    return predictions, {
        "best_epoch": best_epoch,
        "channel_mean": mean.tolist(),
        "channel_sd": sd.tolist(),
    }


def fit_predict_fixed_epochs(X, Y, studies, train_idx, test_idx, channels, cfg,
                             device, use_study, seed, epochs):
    """Refit on every training observation for a preselected epoch count."""
    random.seed(seed); np.random.seed(seed); torch.manual_seed(seed)
    if device.type == "cuda": torch.cuda.manual_seed_all(seed)
    train_studies = sorted(set(studies[train_idx]))
    study_map = {study: i + 1 for i, study in enumerate(train_studies)}
    mean, sd = channel_stats(X, train_idx, channels,
        int(cfg["cnn"].get("normalization_max_sites", 2048)), seed)
    arguments = dict(X=X, Y=Y, studies=studies, channels=channels, mean=mean, sd=sd)
    workers=int(cfg["cnn"]["workers"]); options=dict(batch_size=int(cfg["cnn"]["batch_size"]),
        num_workers=workers,pin_memory=device.type=="cuda",persistent_workers=workers>0)
    loader=DataLoader(TensorSet(indices=train_idx,study_map=study_map,**arguments),shuffle=True,**options)
    model=Net(len(channels),Y.shape[1],len(study_map),cfg["cnn"],use_study).to(device)
    optimizer=torch.optim.AdamW(model.parameters(),lr=float(cfg["cnn"]["learning_rate"]),
                                weight_decay=float(cfg["cnn"]["weight_decay"]))
    for _ in range(int(max(1,epochs))):
        model.train()
        for x,study,y,mask,_ in loader:
            x,study,y,mask=x.to(device),study.to(device),y.to(device),mask.to(device)
            prediction=model(x,study)
            loss=(nn.functional.smooth_l1_loss(prediction,y,reduction="none")*mask).sum()/mask.sum().clamp_min(1)
            if use_study:
                loss=loss+float(cfg["cnn"]["study_embedding_l2"])*model.emb.weight[1:].pow(2).mean()
            optimizer.zero_grad(set_to_none=True);loss.backward();optimizer.step()
    test_loader=DataLoader(TensorSet(indices=test_idx,study_map={},**arguments),shuffle=False,**options)
    predictions=np.full((len(studies),Y.shape[1]),np.nan,np.float32);model.eval()
    with torch.no_grad():
        for x,_,_,_,rows in test_loader:
            x=x.to(device);study=torch.zeros(len(x),dtype=torch.long,device=device)
            predictions[rows.numpy()]=model(x,study).cpu().numpy()
    del loader,test_loader,model,optimizer
    if device.type=="cuda":torch.cuda.empty_cache()
    return predictions,{"best_epoch":int(epochs),"channel_mean":mean.tolist(),"channel_sd":sd.tolist()}


def make_splits(studies, n_repeats, lower, upper, seed):
    counts = pd.Series(studies).value_counts()
    total = len(studies)
    splits = []

    for repeat in range(n_repeats):
        shuffled = counts.sample(frac=1, random_state=seed + repeat)
        cumulative = shuffled.cumsum() / total
        eligible = np.where(
            (cumulative.values >= lower) & (cumulative.values <= upper)
        )[0]

        if len(eligible):
            midpoint = (lower + upper) / 2
            position = eligible[
                np.argmin(np.abs(cumulative.values[eligible] - midpoint))
            ]
        else:
            position = np.argmin(np.abs(cumulative.values - 0.225))

        splits.append(set(shuffled.index[: position + 1]))

    return splits


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--device", default="cuda")
    arguments = parser.parse_args()
    cfg = cfgread(arguments.config)

    root = Path(cfg["project_root"])
    output_directory = root / "outputs" / "cnn"
    cache_directory = root / "cache" / "cnn_tasks"
    output_directory.mkdir(parents=True, exist_ok=True)
    cache_directory.mkdir(parents=True, exist_ok=True)

    sites = (
        pd.read_parquet(root / "prepared" / "lmm_site_predictors.parquet")
        .sort_values("row_index")
        .reset_index(drop=True)
    )
    targets = pd.read_csv(cfg["inputs"]["targets_csv"])
    targets = targets[
        (targets.observation_year >= cfg["predictors"]["year_min"])
        & (targets.observation_year <= cfg["predictors"]["year_max"])
    ]

    channels = json.loads(
        (root / "audit" / "predictor_channels.json").read_text()
    )
    channels = [
        value.decode() if isinstance(value, bytes) else str(value)
        for value in channels
    ]

    tensor_path = root / "prepared" / "cnn_tensors.h5"
    print(f"[DATA] Loading tensor into RAM: {tensor_path}", flush=True)
    with h5py.File(tensor_path, "r") as h5_file:
        X = h5_file["X"][:].astype("float32")
    print(
        f"[DATA] Tensor loaded shape={X.shape} "
        f"RAM={X.nbytes / 1024**3:.2f} GiB",
        flush=True,
    )

    if len(X) != len(sites):
        raise RuntimeError(
            f"Tensor/site mismatch: tensor={len(X)}, sites={len(sites)}"
        )

    target_ids = sorted(targets.target_id.dropna().unique())
    output_names = ["RA_INVARIANT"] + target_ids
    Y = np.full((len(sites), len(output_names)), np.nan, dtype=np.float32)
    site_key = {
        (str(row.site_id), str(row.study_id)): i
        for i, row in sites.iterrows()
    }

    abundance = targets.drop_duplicates(["site_id", "study_id"])
    for row in abundance.itertuples():
        index = site_key.get((str(row.site_id), str(row.study_id)))
        if index is not None:
            Y[index, 0] = row.RA_raw

    target_index = {target: j + 1 for j, target in enumerate(target_ids)}
    for row in targets.itertuples():
        index = site_key.get((str(row.site_id), str(row.study_id)))
        column = target_index.get(row.target_id)
        if index is not None and column is not None:
            Y[index, column] = row.Cs_unweighted_raw

    transformed_targets = logit(Y)
    studies = sites.study_id.astype(str).to_numpy()
    biomes = sites.biome.astype(str).to_numpy()

    predictor_families = {
        "HHLU": list(range(0, 6)),
        "HII": [6],
        "GLCLU": list(range(8, 17)),
        "WORLDPOP": [7],
    }
    family_names = list(predictor_families)
    configurations = [
        "+".join(combination)
        for size in range(1, len(family_names) + 1)
        for combination in itertools.combinations(family_names, size)
    ]

    n_repeats = int(
        cfg["cnn"].get(
            "monte_carlo_repeats",
            cfg["screening"]["monte_carlo_repeats"],
        )
    )
    splits = make_splits(
        studies,
        n_repeats,
        cfg["screening"]["holdout_observation_min"],
        cfg["screening"]["holdout_observation_max"],
        cfg["screening"]["seed"],
    )

    if arguments.device.startswith("cuda") and not torch.cuda.is_available():
        raise RuntimeError(
            "CUDA was requested but PyTorch cannot see a GPU. Check the Slurm "
            "GRES allocation, CUDA_VISIBLE_DEVICES, nvidia-smi, and PyTorch."
        )

    device = torch.device(arguments.device)
    if device.type == "cuda":
        torch.backends.cudnn.benchmark = True
        print(f"[DEVICE] {torch.cuda.get_device_name(0)}", flush=True)
        print(
            f"[CUDA] torch={torch.__version__} runtime={torch.version.cuda}",
            flush=True,
        )

    metric_frames = []

    def run_task(
        configuration,
        analysis,
        replicate,
        train,
        test,
        use_study,
        group="",
    ):
        tag = safe(
            f"{analysis}__{replicate}__{group}__{configuration}"
        )
        metric_path = cache_directory / f"{tag}.csv"
        prediction_path = cache_directory / f"{tag}_pred.csv"

        cached_metrics = read_csv_safe(metric_path)
        cached_predictions = read_csv_safe(prediction_path)
        if not cached_metrics.empty and not cached_predictions.empty:
            print(f"[CACHE] {tag}", flush=True)
            return cached_metrics

        if metric_path.exists() or prediction_path.exists():
            print(
                f"[CACHE INVALID] recomputing {tag}",
                flush=True,
            )

        print(
            f"[TASK START] config={configuration} analysis={analysis} "
            f"replicate={replicate} group={group or 'NA'} "
            f"train={len(train)} test={len(test)}",
            flush=True,
        )

        selected_channels = sorted(
            sum(
                (
                    predictor_families[name]
                    for name in configuration.split("+")
                ),
                [],
            )
        )

        predicted_logits, information = fit_predict(
            X=X,
            Y=transformed_targets,
            studies=studies,
            train_idx=np.asarray(train),
            test_idx=np.asarray(test),
            channels=selected_channels,
            cfg=cfg,
            device=device,
            use_study=use_study,
            seed=cfg["screening"]["seed"] + int(replicate or 0),
        )

        metric_rows = []
        prediction_rows = []

        for column, target_name in enumerate(output_names):
            observed = Y[:, column]
            predicted = sigmoid(predicted_logits[:, column])
            test_metrics = metrics(observed[test], predicted[test])
            component = "RA" if column == 0 else "Cs"

            metric_rows.append(
                {
                    "architecture": "CNN",
                    "component": component,
                    "target_id": target_name,
                    "model_config": configuration,
                    "analysis": analysis,
                    "replicate": replicate,
                    "group": group,
                    "n_train": len(train),
                    "n_studies_train": len(set(studies[train])),
                    "n_studies_test": len(set(studies[test])),
                    "best_epoch": information["best_epoch"],
                    **test_metrics,
                }
            )

            for i in test:
                if np.isfinite(observed[i]) and np.isfinite(predicted[i]):
                    prediction_rows.append(
                        {
                            "site_id": sites.iloc[i].site_id,
                            "study_id": studies[i],
                            "component": component,
                            "target_id": target_name,
                            "model_config": configuration,
                            "analysis": analysis,
                            "replicate": replicate,
                            "group": group,
                            "observed": observed[i],
                            "predicted": predicted[i],
                        }
                    )

        metric_frame = pd.DataFrame(metric_rows, columns=METRIC_COLUMNS)
        prediction_frame = pd.DataFrame(
            prediction_rows, columns=PREDICTION_COLUMNS
        )
        atomic_to_csv(metric_frame, metric_path, METRIC_COLUMNS)
        atomic_to_csv(
            prediction_frame, prediction_path, PREDICTION_COLUMNS
        )

        print(
            f"[TASK COMPLETE] {tag} best_epoch={information['best_epoch']}",
            flush=True,
        )
        return metric_frame

    all_indices = np.arange(len(sites), dtype=np.int64)

    for configuration in configurations:
        for repeat, held_out_studies in enumerate(splits, start=1):
            test = np.where(np.isin(studies, list(held_out_studies)))[0]
            train = np.where(~np.isin(studies, list(held_out_studies)))[0]
            analysis = (
                "BASELINE_HOLDOUT" if repeat == 1 else "MONTE_CARLO"
            )
            metric_frames.append(
                run_task(
                    configuration,
                    analysis,
                    repeat,
                    train,
                    test,
                    True,
                )
            )

        if cfg["screening"].get("run_biome_transferability", True):
            for biome in sorted(set(biomes)):
                inside = np.where(biomes == biome)[0]
                outside = np.where(biomes != biome)[0]

                if (
                    len(inside)
                    >= cfg["screening"]["minimum_test_observations"]
                ):
                    metric_frames.append(
                        run_task(
                            configuration,
                            "BIOME_ALL_MINUS_ONE",
                            0,
                            outside,
                            inside,
                            False,
                            biome,
                        )
                    )

                if (
                    len(inside)
                    >= cfg["screening"]["minimum_training_observations"]
                ):
                    metric_frames.append(
                        run_task(
                            configuration,
                            "BIOME_ONLY_ONE",
                            0,
                            inside,
                            outside,
                            False,
                            biome,
                        )
                    )

        cumulative_metrics = pd.concat(metric_frames, ignore_index=True)
        atomic_to_csv(
            cumulative_metrics,
            output_directory / "cnn_metrics_partial.csv",
            METRIC_COLUMNS,
        )
        print(f"[CNN] {configuration} complete", flush=True)

    final_metrics = pd.concat(metric_frames, ignore_index=True)
    atomic_to_csv(
        final_metrics, output_directory / "cnn_metrics.csv", METRIC_COLUMNS
    )
    combine_prediction_caches(
        cache_directory, output_directory / "cnn_predictions.csv"
    )
    (output_directory / "CNN_COMPLETE").write_text(
        "completed\n", encoding="utf-8"
    )
    print("[CNN COMPLETE]", flush=True)


if __name__ == "__main__":
    main()
