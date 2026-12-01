#!/usr/bin/env python3
"""ilastik tile worker of ILASTIK_ZARR: reads one tile of an OME-Zarr image (with a margin) per
timepoint, runs an ilastik pixel-classification project on them, and writes the probabilities of
the tile's core into an existing probability store (made by ZARRSMITH_ALLOCATE).

Runs in the ZarrSmith environment of the ilastik_zarrsmith image: ZarrSmith reads and writes the
OME-Zarr stores (any NGFF version, zarr v2 or v3, sharded or not), and ilastik, which has its own
Python, gets the tiles as .npy files through ilastik_bridge.py, started once per task.

Writes are safe in parallel: each task writes only its core (up to where the next tile starts), and
the core must cover whole chunks (or shards) of the output, which is checked before ilastik runs.
"""

import argparse
import json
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


def optional_int(value):
    return None if value in (None, "", "None", "null") else int(float(value))


def bridge(ilastik_python, *args):
    """Run ilastik_bridge.py with ilastik's own Python (it sits next to this script)."""
    script = str(Path(__file__).resolve().with_name("ilastik_bridge.py"))
    return subprocess.run([ilastik_python, script, *args], check=True, stdout=subprocess.PIPE, text=True).stdout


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
    p.add_argument("--output-zarr", required=True, help="Probability OME-Zarr made by ZARRSMITH_ALLOCATE")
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

    info = json.loads(bridge(args.ilastik_python, "inspect", "--project", args.project).strip().splitlines()[-1])
    n_classes, is_2d = len(info["classes"]), info["is_2d"]
    halo = args.halo if args.halo is not None else info["halo"]
    print(f"[worker] {n_classes} classes {info['classes']}, 2D features: {is_2d}, margin {halo} voxel(s)", flush=True)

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
                    "--project", args.project, "--jobs", str(workdir / "jobs.json")], check=True)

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
