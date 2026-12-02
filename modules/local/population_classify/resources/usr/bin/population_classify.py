#!/usr/bin/env python3

"""
Classify the cells of one sample into populations by their mean intensity in one or more
channels, from a per-cell features CSV (`zarrsmith measure`, usually filtered by
`zarrsmith filter-labels`).

For every classified channel (its `mean_intensity_ch<i>_<name>` column):

  1. cells whose mean is NaN in any classified channel are dropped (e.g. cells reaching outside
     the mask of an intensity image that is NaN there);
  2. the means are scaled per sample to [0, 1]: (mean - min) / (percentile_high - min), clipped,
     with percentile_high the --percentile_high-th percentile (99.99 by default);
  3. the raw means are thresholded: multiotsu (--classes classes, 0..classes-1) or one of
     otsu, triangle, yen, li (2 classes: 0 below, 1 above the threshold).

Writes:
  - the per-cell table: the classified cells with every input column, plus `volume_um3` (when
    the labels give a voxel size), `scaled_<channel>` and `population_<channel>`;
  - a one-row sample summary: cell counts, per channel the method, thresholds, mean raw and
    scaled intensity, normalisation bounds and the proportion of each class;
  - a JSON with the settings and values used;
  - with --labels, one uint8 label OME-Zarr per channel, `<id>_population_<channel>.ome.zarr`:
    every cell painted with its class + 1 (0: background and dropped cells), on every pyramid
    level of the labels.
"""

import argparse
import copy
import json
import re
import sys
from importlib.metadata import version
from pathlib import Path

import dask.array as da
import numpy as np
import pandas as pd
from skimage.filters import (threshold_li, threshold_multiotsu, threshold_otsu,
                             threshold_triangle, threshold_yen)

BINARY_METHODS = {"otsu": threshold_otsu, "triangle": threshold_triangle,
                  "yen": threshold_yen, "li": threshold_li}
METHODS = ("multiotsu", *BINARY_METHODS)
MEAN_COLUMN = re.compile(r"^mean_intensity_ch(\d+)(?:_(.+))?$")
EPS = 1e-8
MIN_CELLS = 3


def parse_args():
    parser = argparse.ArgumentParser(
        description="Classify cells into populations by their mean intensity in one or more channels."
    )
    parser.add_argument("--features", required=True, type=Path,
                        help="Per-cell features CSV (zarrsmith measure / filter-labels).")
    parser.add_argument("--id", required=True, help="Sample name (first column of the summary).")
    parser.add_argument("--channels", required=True,
                        help="Channels to classify, separated by ';' or ',': names (as in the "
                             "mean_intensity_ch<i>_<name> columns), indices, or column names.")
    parser.add_argument("--methods", default="multiotsu",
                        help=f"Threshold method per channel ({', '.join(METHODS)}), one for all or one "
                             "per channel, separated by ';' or ','. Default: multiotsu.")
    parser.add_argument("--classes", type=int, default=3,
                        help="Number of classes of multiotsu. Default: 3.")
    parser.add_argument("--percentile_high", type=float, default=99.99,
                        help="Percentile mapped to 1 by the per-sample scaling. Default: 99.99.")
    parser.add_argument("--labels", type=Path, default=None,
                        help="Label OME-Zarr the features were measured on (the filtered labels): gives "
                             "the voxel size and is painted into the population label images.")
    parser.add_argument("--labels_level", type=int, default=0,
                        help="Level of --labels the features were measured at. Default: 0.")
    parser.add_argument("--cells_output", required=True, type=Path, help="Per-cell CSV.")
    parser.add_argument("--summary_output", required=True, type=Path, help="One-row summary CSV.")
    parser.add_argument("--settings_output", required=True, type=Path, help="Settings JSON.")
    parser.add_argument("--populations_dir", type=Path, default=Path("."),
                        help="Directory of the population label images (with --labels). Default: .")
    return parser.parse_args()


def fail(message):
    sys.exit(f"population_classify: error: {message}")


def tokens(text):
    return [t.strip() for t in re.split(r"[;,]", text or "") if t.strip()]


def sanitize(name):
    return re.sub(r"[^0-9A-Za-z]+", "_", str(name)).strip("_")


def resolve_columns(specs, columns):
    """(column, label) of the mean intensity column of each channel spec."""
    means = {}
    for col in columns:
        match = MEAN_COLUMN.match(col)
        if match:
            means[col] = (int(match.group(1)), match.group(2))
    if not means:
        fail(f"no mean_intensity_ch<i> column in the features: {list(columns)}.")
    resolved = []
    for spec in specs:
        if spec in means:
            col = spec
        elif spec.isdigit():
            col = next((c for c, (i, _) in means.items() if i == int(spec)), None)
        else:
            col = next((c for c, (_, name) in means.items() if name == sanitize(spec)), None)
        if col is None:
            available = [name or f"ch{i}" for i, name in means.values()]
            fail(f"no mean intensity column for channel {spec!r}. Channels measured: {available}.")
        index, name = means[col]
        resolved.append((col, name or f"ch{index}"))
    labels = [label for _, label in resolved]
    if len(set(labels)) != len(labels):
        fail(f"a channel is given twice: {labels}.")
    return resolved


def classify(values, method, classes):
    """Population (0-based) of every value, and the threshold(s)."""
    if method == "multiotsu":
        thresholds = threshold_multiotsu(values, classes=classes)
        return np.digitize(values, bins=thresholds), [float(t) for t in thresholds], classes
    threshold = float(BINARY_METHODS[method](values))
    return (values > threshold).astype(np.int64), [threshold], 2


def remap(block, lookup):
    out = np.zeros(block.shape, dtype=np.uint8)
    inside = (block > 0) & (block < lookup.size)
    out[inside] = lookup[block[inside]]
    return out


def write_population_masks(labels_path, table, labels_level, populations, out_dir, sample_id):
    """One uint8 label OME-Zarr per channel: every cell painted with its class + 1."""
    import zarr
    import zarrsmith.microscope_manager as mm
    from zarrsmith.utils.axes import metadata_axes

    labels = mm.ZarrManager(str(labels_path), mode="r")
    axes = metadata_axes(labels.metadata)
    if "c" in axes:
        fail(f"the labels have a channel axis (axes {axes}).")
    has_t = "t" in axes
    if has_t and "timepoint" not in table.columns and int(labels.data[0].shape[axes.index("t")]) != 1:
        fail(f"the labels have a time axis (axes {axes}) but the features have no 'timepoint' column.")
    timepoints = (table["timepoint"].astype(int).to_numpy() if "timepoint" in table.columns
                  else np.zeros(len(table), dtype=int))
    ids = table["label"].astype(np.int64).to_numpy()
    fmt = int(labels.metadata.get("zarr_format") or 3)
    written = []
    for label, classes in populations.items():
        def lookup(t):
            keep = timepoints == t
            size = int(ids[keep].max()) + 1 if keep.any() else 1
            table_ = np.zeros(size, dtype=np.uint8)
            table_[ids[keep]] = classes[keep] + 1
            return table_

        out_levels = []
        for level in labels.data:
            level = da.asarray(level)
            if not has_t:
                out_levels.append(level.map_blocks(remap, lookup(0), dtype=np.uint8))
                continue
            ti = axes.index("t")
            frames = [da.take(level, [t], axis=ti).map_blocks(remap, lookup(t), dtype=np.uint8)
                      for t in range(level.shape[ti])]
            out_levels.append(da.concatenate(frames, axis=ti).rechunk(level.chunks))

        metadata = copy.deepcopy(labels.metadata)
        metadata.pop("shards", None)  # sized for the labels' dtype (e.g. uint32)
        metadata["data_type"] = "label"
        metadata["dtype"] = "uint8"
        metadata["size"] = [tuple(int(n) for n in lv.shape) for lv in out_levels]
        metadata["chunksize"] = [tuple(int(ch[0]) for ch in lv.chunks) for lv in out_levels]
        path = out_dir / f"{sample_id}_population_{label}.ome.zarr"
        mm.ArrayManager(out_levels, metadata).to_zarr(
            str(path), zarr_format=fmt, ngff_version="0.4" if fmt == 2 else "0.5",
            drop_singleton=False, overwrite=True, progress=False,
        )
        zarr.open_group(str(path), mode="r+").attrs["population_classify"] = {
            "channel": label, "values": "class + 1 (0: background or not classified)",
            "labels": str(Path(labels_path).resolve()), "labels_level": int(labels_level),
        }
        written.append(str(path))
    return written


def voxel_info(labels_path, level):
    """(voxel volume, scales, units) of a level of the labels."""
    import zarrsmith.microscope_manager as mm

    labels = mm.ZarrManager(str(labels_path), mode="r")
    if not 0 <= level < len(labels.data):
        fail(f"labels level {level} is out of range ({len(labels.data)} level(s)).")
    scales = [float(s) for s in labels.metadata["scales"][level]]
    units = list(labels.metadata.get("units") or [])
    return float(np.prod(scales)), scales, units


def main():
    args = parse_args()
    specs = tokens(args.channels)
    if not specs:
        fail("no channel to classify.")
    methods = [m.lower() for m in tokens(args.methods)] or ["multiotsu"]
    if len(methods) == 1:
        methods = methods * len(specs)
    if len(methods) != len(specs):
        fail(f"{len(methods)} methods for {len(specs)} channels: give one for all or one per channel.")
    for method in methods:
        if method not in METHODS:
            fail(f"unknown method {method!r}: use one of {METHODS}.")
    if args.classes < 2:
        fail("--classes must be at least 2.")
    if not 0 < args.percentile_high <= 100:
        fail("--percentile_high must be in (0, 100].")

    table = pd.read_csv(args.features)
    if "label" not in table.columns:
        fail(f"the features have no 'label' column: {list(table.columns)}.")
    channels = resolve_columns(specs, table.columns)
    n_input = len(table)

    valid = np.ones(n_input, dtype=bool)
    for col, _ in channels:
        valid &= np.isfinite(pd.to_numeric(table[col], errors="coerce").to_numpy(dtype=float))
    cells = table.loc[valid].reset_index(drop=True)
    n_cells = len(cells)
    print(f"{args.id}: {n_input} cells, {n_cells} with a finite mean in {[c for _, c in channels]}", flush=True)

    voxel_volume, scales, units = (voxel_info(args.labels, args.labels_level) if args.labels
                                   else (None, None, None))
    if voxel_volume is not None and "area" in cells.columns:
        cells["volume_um3"] = cells["area"] * voxel_volume

    summary = {"dataset_id": args.id, "status": "ok", "n_cells_input": n_input,
               "n_cells_dropped_nan": n_input - n_cells, "n_cells_total": n_cells}
    settings = {"id": args.id, "features": str(args.features.resolve()), "classes": args.classes,
                "percentile_high": args.percentile_high, "channels": {},
                "labels": str(args.labels.resolve()) if args.labels else None,
                "labels_level": args.labels_level, "voxel_size": scales, "units": units,
                "version": {"zarrsmith": version("zarrsmith"), "scikit-image": version("scikit-image")}}
    populations = {}
    errors = []

    for (col, label), method in zip(channels, methods):
        values = cells[col].to_numpy(dtype=float)
        entry = {"column": col, "method": method}
        n_classes = args.classes if method == "multiotsu" else 2
        population = np.full(n_cells, -1, dtype=np.int64)
        thresholds, low, high = [], np.nan, np.nan
        scaled = np.full(n_cells, np.nan)
        if n_cells >= MIN_CELLS:
            low = float(np.min(values))
            high = float(np.percentile(values, args.percentile_high))
            scaled = np.clip((values - low) / (high - low + EPS), 0.0, 1.0)
            try:
                population, thresholds, n_classes = classify(values, method, args.classes)
            except (ValueError, RuntimeError) as error:
                errors.append(f"{label}: {error}")
        else:
            errors.append(f"{label}: fewer than {MIN_CELLS} cells")

        classified = population >= 0
        cells[f"scaled_{label}"] = scaled
        cells[f"population_{label}"] = pd.array(np.where(classified, population, 0), dtype="Int64")
        if not classified.all():
            cells.loc[~classified, f"population_{label}"] = pd.NA
        counts = (np.bincount(population[classified], minlength=n_classes) if classified.any()
                  else np.zeros(n_classes, dtype=int))
        summary.update({
            f"method_{label}": method,
            f"thresholds_{label}": ";".join(f"{t:g}" for t in thresholds),
            f"mean_{label}": float(np.mean(values)) if n_cells else np.nan,
            f"mean_scaled_{label}": float(np.nanmean(scaled)) if n_cells >= MIN_CELLS else np.nan,
            f"norm_min_{label}": low,
            f"norm_max_{label}": high,
        })
        for i, count in enumerate(counts):
            summary[f"prop_{label}_class{i}"] = count / n_cells if classified.any() else np.nan
        entry.update({"thresholds": thresholds, "n_classes": int(n_classes),
                      "normalization": {"min": low, f"p{args.percentile_high:g}": high}})
        settings["channels"][label] = entry
        populations[label] = population
        print(f"  {label} ({col}): {method}, thresholds {thresholds}, class counts {counts.tolist()}", flush=True)

    if errors:
        summary["status"] = "not classified: " + "; ".join(errors)
        print(f"WARNING: {summary['status']}", flush=True)

    for path in (args.cells_output, args.summary_output, args.settings_output):
        path.parent.mkdir(parents=True, exist_ok=True)
    cells.to_csv(args.cells_output, index=False)
    pd.DataFrame([summary]).to_csv(args.summary_output, index=False)

    if args.labels:
        args.populations_dir.mkdir(parents=True, exist_ok=True)
        settings["population_labels"] = write_population_masks(
            args.labels, cells, args.labels_level, populations, args.populations_dir, args.id)
    with open(args.settings_output, "w") as handle:
        json.dump(settings, handle, indent=2)
    print(f"Wrote {args.cells_output}, {args.summary_output}, {args.settings_output}")


if __name__ == "__main__":
    main()
