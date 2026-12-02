#!/usr/bin/env python3

"""
Compute a foreground (tissue) mask of one channel of an OME-Zarr image with tapenade's
`compute_mask` and write it as a uint8 label OME-Zarr (1 = mask, 0 = background).

The channel is chosen by name (default "DAPI", the omero channel label) or by index. The
mask is computed once, at --level, one timepoint at a time; the other pyramid levels are
that mask resized with nearest neighbour (pixel centres) to the exact shape of each level of
the image, so the mask lines up level for level with it (--levels all), or from --level on
(--levels from_level). The output keeps the image's voxel sizes, units, translations, chunks
and zarr format (v2 -> NGFF 0.4, v3 -> NGFF 0.5), has no channel axis, and records the
settings used in its attributes (`tapenade_mask`).

Reading and writing go through ZarrSmith, the same way `zarrsmith threshold` writes labels.
"""

import argparse
import copy
import os
import sys
from importlib.metadata import version
from pathlib import Path

import dask.array as da
import numpy as np
import zarr
import zarrsmith.microscope_manager as mm
from tapenade.preprocessing import compute_mask
from zarrsmith.utils.axes import metadata_axes, metadata_axis_size
from zarrsmith.utils.labels import resolve_channel

METHODS = ("snp otsu", "otsu", "threshold")
POST_PROCESSING = ("none", "fill_holes", "convex_hull")


def str2bool(value):
    text = str(value).strip().lower()
    if text in ("true", "1", "yes", "y"):
        return True
    if text in ("false", "0", "no", "n"):
        return False
    raise argparse.ArgumentTypeError(f"Expected true or false, got {value!r}.")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Mask one channel of an OME-Zarr image with tapenade's compute_mask "
                    "and write the mask as a label OME-Zarr."
    )
    parser.add_argument("--input", required=True, type=Path, help="Input OME-Zarr image.")
    parser.add_argument("--output", required=True, type=Path, help="Output mask OME-Zarr.")
    parser.add_argument("--channel", default="DAPI",
                        help="Channel to mask: its name or its index. Default: DAPI.")
    parser.add_argument("--level", type=int, default=0,
                        help="Pyramid level the mask is computed at. Default: 0.")
    parser.add_argument("--levels", choices=("all", "from_level"), default="all",
                        help="all: every level of the image (finer ones upsampled); "
                             "from_level: --level and the coarser ones. Default: all.")
    # tapenade.preprocessing.compute_mask options. Defaults are tapenade's, except sigma_blur,
    # which tapenade requires.
    parser.add_argument("--method", choices=METHODS, default="snp otsu",
                        help="snp otsu (signal-noise product), otsu, or threshold (fixed value). "
                             "Default: snp otsu.")
    parser.add_argument("--sigma_blur", type=float, default=3.0,
                        help="Gaussian blur sigma in pixels of --level, about 1/3 of the typical "
                             "object diameter. Default: 3.")
    parser.add_argument("--threshold_factor", type=float, default=1.0,
                        help="Factor on the threshold (snp otsu, otsu). Default: 1.")
    parser.add_argument("--threshold_value", type=float, default=0.5,
                        help="Fixed threshold on the raw (blurred) values, for --method threshold. "
                             "Default: 0.5.")
    parser.add_argument("--post_processing", choices=POST_PROCESSING, default="fill_holes",
                        help="fill_holes (3D, then each plane along every axis), convex_hull, or none. "
                             "Default: fill_holes.")
    parser.add_argument("--keep_largest_cc", type=str2bool, default=True,
                        help="Keep only the largest connected component. Default: true.")
    parser.add_argument("--registered_image", type=str2bool, default=False,
                        help="snp otsu only: ignore zero voxels (e.g. padding of a registered image). "
                             "Default: false.")
    parser.add_argument("--n_erosion_steps", type=int, default=0,
                        help="Binary erosion iterations after post-processing (the image border is "
                             "not eroded). Default: 0.")
    return parser.parse_args()


def nearest_resize(mask, shape, axes):
    """Nearest-neighbour resize of ``mask`` to ``shape`` by pixel centres (output voxel i samples
    input voxel floor((i + 0.5) * n_in / n_out)); t is never resized. Only the output is allocated."""
    if mask.shape == tuple(shape):
        return mask
    index = []
    for ax, n_in, n_out in zip(axes, mask.shape, shape):
        if ax == "t":
            if n_in != n_out:
                raise ValueError(f"Timepoints differ between levels ({n_in} vs {n_out}).")
            index.append(np.arange(n_in))
        else:
            idx = np.floor((np.arange(n_out) + 0.5) * n_in / n_out).astype(np.int64)
            index.append(np.minimum(idx, n_in - 1))
    return mask[np.ix_(*index)]


def drop_axis_per_level(values, i):
    return [tuple(v for j, v in enumerate(level) if j != i) for level in values]


def as_bool_mask(mask):
    """compute_mask returns booleans, except convex_hull, which resizes back to float."""
    mask = np.asarray(mask)
    return mask > 0.5 if np.issubdtype(mask.dtype, np.floating) else mask.astype(bool)


def main():
    args = parse_args()

    if args.output.exists() and os.path.realpath(args.output) == os.path.realpath(args.input):
        sys.exit(f"tapenade_mask: error: the output {args.output} is the input image.")

    image = mm.ZarrManager(str(args.input), mode="r")
    axes = metadata_axes(image.metadata)
    names = list(image.metadata.get("channel_names") or [])
    n_levels = len(image.data)

    try:
        c = resolve_channel(args.channel, names, metadata_axis_size(image.metadata, "c"))
    except ValueError as error:
        sys.exit(f"tapenade_mask: error: {error}")
    if not 0 <= args.level < n_levels:
        sys.exit(f"tapenade_mask: error: level {args.level} is out of range for an image with "
                 f"{n_levels} level(s).")
    if not any(ax in axes for ax in "zyx"):
        sys.exit(f"tapenade_mask: error: the image has no spatial axes (axes {axes}).")

    c_index = axes.index("c") if "c" in axes else None
    out_axes = axes.replace("c", "")
    channel_name = names[c] if c < len(names) else str(c)
    data = da.asarray(image.data[args.level])
    if c_index is not None:
        data = data[tuple(c if ax == "c" else slice(None) for ax in axes)]

    settings = dict(
        method=args.method,
        sigma_blur=args.sigma_blur,
        threshold_factor=args.threshold_factor,
        threshold_value=args.threshold_value,
        post_processing_method=args.post_processing,
        keep_largest_cc=args.keep_largest_cc,
        registered_image=args.registered_image,
        n_erosion_steps=args.n_erosion_steps,
    )

    # One timepoint at a time: compute_mask takes one spatial volume (tapenade treats a 4D array as
    # TZYX, which would also be wrong for e.g. CZYX).
    n_t = data.shape[0] if "t" in out_axes else 1
    frames = []
    for t in range(n_t):
        frame = np.asarray(data[t] if "t" in out_axes else data)
        print(f"Channel {channel_name}, level {args.level}, timepoint {t}: shape {frame.shape}, "
              f"computing the mask ({args.method})", flush=True)
        try:
            mask = compute_mask(frame, n_jobs=1, **settings)
        except ValueError as error:
            # e.g. keep_largest_cc on an empty mask (np.argmax of an empty bincount)
            sys.exit(f"tapenade_mask: error: compute_mask failed on timepoint {t}: {error}")
        frames.append(as_bool_mask(mask).astype(np.uint8))
    canonical = np.stack(frames, axis=0) if "t" in out_axes else frames[0]
    voxels = [int(np.count_nonzero(f)) for f in frames]
    print(f"Mask voxels per timepoint at level {args.level}: {voxels}", flush=True)

    # The pyramid: the image's levels, the mask resized to each of them.
    keep = range(n_levels) if args.levels == "all" else range(args.level, n_levels)
    out_levels = []
    for k in keep:
        level = da.asarray(image.data[k])
        shape = tuple(n for i, n in enumerate(level.shape) if i != c_index)
        chunks = tuple(int(ch[0]) for i, ch in enumerate(level.chunks) if i != c_index)
        array = canonical if k == args.level else nearest_resize(canonical, shape, out_axes)
        out_levels.append(da.from_array(array, chunks=chunks))

    metadata = copy.deepcopy(image.metadata)
    if c_index is not None:
        for key in ("size", "chunksize"):
            if metadata.get(key):
                metadata[key] = drop_axis_per_level(metadata[key], c_index)
    if args.levels == "from_level":
        for key in ("scales", "translations"):
            if metadata.get(key):
                metadata[key] = list(metadata[key])[args.level:]
    # The image's shards have its channel axis and dtype: ZarrSmith sizes new ones for the mask.
    for key in ("channel_names", "channel_colors", "display_windows", "shards"):
        metadata.pop(key, None)
    metadata["axes"] = out_axes
    metadata["data_type"] = "label"
    metadata["size"] = [tuple(int(n) for n in level.shape) for level in out_levels]
    metadata["chunksize"] = [tuple(int(ch[0]) for ch in level.chunks) for level in out_levels]
    metadata["dtype"] = "uint8"

    fmt = int(image.metadata.get("zarr_format") or 3)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    mm.ArrayManager(out_levels, metadata).to_zarr(
        str(args.output), zarr_format=fmt, ngff_version="0.4" if fmt == 2 else "0.5",
        drop_singleton=False, overwrite=True, progress=False,
    )

    record = {
        "channel": channel_name,
        "channel_index": int(c),
        "level": int(args.level),
        "levels": args.levels,
        **settings,
        "mask_voxels_per_timepoint": voxels,
        "tapenade": version("tapenade"),
        "zarrsmith": version("zarrsmith"),
    }
    zarr.open_group(str(args.output), mode="r+").attrs["tapenade_mask"] = record
    print(f"Wrote {args.output}: mask of channel {channel_name} at level {args.level}, "
          f"{len(out_levels)} level(s)")


if __name__ == "__main__":
    main()
