#!/usr/bin/env python3
"""ilastik tile worker of ILASTIK_ZARR: reads one tile of an OME-Zarr image (with a margin) per
timepoint, runs an ilastik pixel-classification project on them, and writes the probabilities of
the tile's core into an existing probability store (made by ALLOCATE).

Runs in the ZarrSmith environment of the ilastik_zarrsmith image: ZarrSmith reads and writes the
OME-Zarr stores (any NGFF version, zarr v2 or v3, sharded or not), and ilastik, which has its own
Python, gets the tiles as .npy files through ilastik_bridge.py, started once per task.

Writes are safe in parallel: each task writes only its core (up to where the next tile starts), and
the core must cover whole chunks (or shards) of the output, which is checked before ilastik runs.
"""

import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import zarr

import zarrsmith.microscope_manager as mm
from zarrsmith.utils.write_image_region import check_region_aligned

SPATIAL = "zyx"


#: How far a feature reaches, in units of its sigma, beyond a plain Gaussian. The structure tensor
#: smooths the gradient products again with an outer scale of about half its sigma, so it reaches
#: about 1.5 sigma; the others (Gaussian, Laplacian, gradient magnitude, difference of Gaussians,
#: Hessian eigenvalues) reach 1 sigma.
FEATURE_REACH = {"StructureTensorEigenvalues": 1.5}
#: Sigma assumed when the project records no feature selection.
DEFAULT_SIGMA = 1.6


def _text(values):
    return [v.decode("utf-8") if isinstance(v, bytes) else str(v) for v in np.asarray(values).ravel()]


def project_classes(path):
    """The class names of the ilastik project (.ilp, an HDF5 file): one probability channel each."""
    import h5py

    if not os.path.exists(path):
        raise FileNotFoundError(f"ilastik project file not found: {path}")
    with h5py.File(path, "r") as f:
        if "PixelClassification/LabelNames" not in f:
            raise KeyError(f"{path}: no '/PixelClassification/LabelNames' (not a pixel-classification project?).")
        return _text(f["PixelClassification/LabelNames"][()])


def _max_sigma(f):
    """The largest effective sigma over the enabled features (each scale times its reach)."""
    if "FeatureSelections/Scales" not in f or "FeatureSelections/SelectionMatrix" not in f:
        return DEFAULT_SIGMA
    scales = np.asarray(f["FeatureSelections/Scales"][()], dtype=float).ravel()
    matrix = np.asarray(f["FeatureSelections/SelectionMatrix"][()])
    if matrix.size == 0 or not np.any(matrix):
        return DEFAULT_SIGMA
    feature_ids = _text(f["FeatureSelections/FeatureIds"][()]) if "FeatureSelections/FeatureIds" in f else []
    if matrix.ndim != 2 or len(feature_ids) != matrix.shape[0]:  # unknown layout: every feature as a Gaussian
        active = np.where(matrix.reshape(-1, len(scales)).any(axis=0))[0]
        return float(np.max(scales[active])) if len(active) else DEFAULT_SIGMA
    effective = [scales[j] * FEATURE_REACH.get(feature, 1.0)
                 for i, feature in enumerate(feature_ids) for j in np.where(matrix[i])[0]]
    return float(max(effective)) if effective else DEFAULT_SIGMA


def project_features(path):
    """(is_2d, halo): whether the features are computed in 2D, and the margin in voxels read around a
    tile (3.5 x the largest effective sigma, rounded up)."""
    import h5py

    with h5py.File(path, "r") as f:
        is_2d = bool(np.any(f["FeatureSelections/ComputeIn2d"][()])) if "FeatureSelections/ComputeIn2d" in f else False
        halo = int(math.ceil(3.5 * _max_sigma(f)))
    return is_2d, halo


def optional_int(value):
    return None if value in (None, "", "None", "null") else int(float(value))


def output_level0(path):
    """The level-0 array of the probability store, and its axes."""
    root = zarr.open_group(path, mode="r+")
    attrs = root.attrs.asdict()
    multiscales = (attrs.get("ome") or attrs).get("multiscales") or [{}]
    dataset = (multiscales[0].get("datasets") or [{"path": "0"}])[0]["path"]
    axes = "".join(a["name"] if isinstance(a, dict) else str(a) for a in multiscales[0].get("axes", [])) or "tczyx"
    return root[dataset], axes.lower()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input-zarr", required=True, help="Raw OME-Zarr image")
    p.add_argument("--output-zarr", required=True, help="Probability OME-Zarr made by ALLOCATE")
    p.add_argument("--project", required=True, help="ilastik project (.ilp)")
    p.add_argument("--ilastik-python", required=True, help="ilastik's own Python, e.g. /opt/ilastik-1.4.2-Linux/bin/python3")
    p.add_argument("--level", type=optional_int, default=0, help="Pyramid level of the tile bounds (only 0)")
    p.add_argument("--c-index", type=int, default=0, help="Input channel given to ilastik")
    p.add_argument("--t-min", type=optional_int, help="First timepoint (default 0)")
    p.add_argument("--t-max", type=optional_int, help="Last timepoint, exclusive (default: all)")
    for ax in SPATIAL:
        p.add_argument(f"--{ax}-min", type=optional_int, help=f"Tile start along {ax} (default 0)")
        p.add_argument(f"--{ax}-max", type=optional_int, help=f"Tile end along {ax}, exclusive (default: the end)")
        p.add_argument(f"--{ax}-core-max", type=optional_int,
                       help=f"End of the part this tile writes along {ax} (the next tile's start; default: the tile end)")
    p.add_argument("--halo", type=optional_int, help="Margin read around the tile (default: from the project's features)")
    p.add_argument("--workdir", default=None, help="Folder for the .npy tiles (default: a temporary folder here)")
    args = p.parse_args()

    if args.level not in (None, 0):
        sys.exit(f"ILASTIK_ZARR: tiles of level {args.level} are not supported; plan the tiles at level 0.")

    classes = project_classes(args.project)
    n_classes = len(classes)
    is_2d, project_halo = project_features(args.project)
    halo = args.halo if args.halo is not None else project_halo
    print(f"[worker] {n_classes} classes {classes}, 2D features: {is_2d}, margin {halo} voxel(s)", flush=True)

    raw = mm.ZarrManager(args.input_zarr, mode="r")
    in_axes = "".join(raw.metadata["axes"]).lower()
    shape = dict(zip(in_axes, raw.data[0].shape))
    out, out_axes = output_level0(args.output_zarr)
    out_shape = dict(zip(out_axes, out.shape))
    if out_shape.get("c") != n_classes:
        sys.exit(f"ILASTIK_ZARR: the output store has {out_shape.get('c')} channel(s) but the project has "
                 f"{n_classes} classes; it was allocated from another project.")

    # the tile, and the part of it this task writes (its core)
    bounds, core = {}, {}
    for ax in SPATIAL:
        if ax not in in_axes:
            continue
        lo = getattr(args, f"{ax}_min") or 0
        hi = getattr(args, f"{ax}_max") if getattr(args, f"{ax}_max") is not None else shape[ax]
        if not 0 <= lo < hi <= shape[ax]:
            sys.exit(f"ILASTIK_ZARR: bad {ax} range [{lo}, {hi}) for an image of {shape[ax]}.")
        core_hi = getattr(args, f"{ax}_core_max")
        bounds[ax], core[ax] = (lo, hi), (lo, hi if core_hi is None else min(core_hi, hi))
    n_t = shape.get("t", 1)
    t0 = args.t_min or 0
    t1 = args.t_max if args.t_max is not None else n_t
    if not 0 <= t0 < t1 <= n_t:
        sys.exit(f"ILASTIK_ZARR: bad t range [{t0}, {t1}) for {n_t} timepoint(s).")

    def out_index(t):
        return tuple(slice(t, t + 1) if ax == "t" else slice(None) if ax == "c" else slice(*core[ax])
                     for ax in out_axes)

    # parallel tasks must not share a chunk: refuse before running ilastik
    check_region_aligned(out, out_index(t0), axes=out_axes, level=0)

    margin = {ax: (0 if (is_2d and ax == "z") else halo) for ax in bounds}
    workdir = Path(args.workdir or tempfile.mkdtemp(prefix="ilastik_tiles_", dir="."))
    workdir.mkdir(parents=True, exist_ok=True)
    jobs, crops = [], {}
    for t in range(t0, t1):
        selection = {ax: bounds[ax] for ax in bounds}
        if "t" in in_axes:
            selection["t"] = t
        if "c" in in_axes:
            selection["c"] = args.c_index
        region = raw.read_region(0, halo=margin, **selection)
        block = region.data
        for ax in "tczyx":  # ilastik gets (t, c, z, y, x), with axes of 1 where the image has none
            if ax not in region.axes:
                block = np.expand_dims(block, axis="tczyx".index(ax))
        crop = dict(zip(region.axes, region.crop))
        crops[t] = tuple(slice(crop[ax].start + (core[ax][0] - bounds[ax][0]),
                               crop[ax].start + (core[ax][1] - bounds[ax][0])) if ax in core else slice(None)
                         for ax in SPATIAL)
        tile_in, tile_out = workdir / f"t{t}_in.npy", workdir / f"t{t}_out.npy"
        np.save(tile_in, np.ascontiguousarray(block))
        jobs.append({"input": str(tile_in), "output": str(tile_out), "t": t})
    (workdir / "jobs.json").write_text(json.dumps(jobs))

    print(f"[worker] ilastik on {len(jobs)} timepoint(s) of tile {bounds}, writing {core}", flush=True)
    subprocess.run([args.ilastik_python, str(Path(__file__).resolve().with_name("ilastik_bridge.py")), "run",
                    "--project", args.project, "--jobs", str(workdir / "jobs.json"), "--n-classes", str(n_classes)],
                   check=True)

    for job in jobs:
        t = job["t"]
        prob = np.load(job["output"])  # (classes, z, y, x) over the read block
        if "z" not in in_axes:
            prob = prob[:, 0]
        prob = prob[(slice(None),) + tuple(crops[t][i] for i, ax in enumerate(SPATIAL) if ax in in_axes)]
        if out.dtype == np.uint8 and prob.dtype != np.uint8:
            prob = np.rint(np.clip(prob, 0, 1) * 255).astype(np.uint8)
        data = prob.astype(out.dtype, copy=False)
        if "t" in out_axes:
            data = data[np.newaxis]
        out[out_index(t)] = data
        os.remove(job["input"])
        os.remove(job["output"])
        print(f"[worker] wrote t={t} {core}", flush=True)


if __name__ == "__main__":
    main()
