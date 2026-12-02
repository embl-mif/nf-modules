#!/usr/bin/env python3

"""
Enhance the local contrast of one channel of an OME-Zarr image inside a mask, with tapenade's
`local_contrast_enhancement`, and write a copy of the image with the enhanced channel appended
(named `<channel><suffix>`, default `DAPI_enhanced`, with the channel's colour).

tapenade stretches the intensities between local percentiles (perc_low, perc_high) computed over
the masked voxels of boxes of 2 * box_size + 1 voxels, interpolated linearly between the boxes,
and maps them to [0, 1], 0 outside the mask. The enhancement is computed once, at --level, one
timepoint at a time, on the mask resized (nearest) to that level when needed (e.g. the output of
TAPENADE_MASK). The other pyramid levels of the new channel are the enhanced image resized
linearly to the exact shape of each level, with anti-aliasing where it shrinks.

An OME-Zarr image has one data type for all its channels, so [0, 1] is stored in the image's own
type: scaled to the full range of an integer type (0..65535 for uint16), as it is for a float
type. The output keeps the image's voxel sizes, units, translations, chunks and zarr format
(v2 -> NGFF 0.4, v3 -> NGFF 0.5), and records the settings used in its attributes
(`tapenade_local_contrast`).

Reading and writing go through ZarrSmith, the same way `zarrsmith mask` appends a channel.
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
from skimage.transform import resize
from tapenade.preprocessing import local_contrast_enhancement
from zarrsmith.utils.axes import metadata_axes
from zarrsmith.utils.labels import resolve_channel


def parse_args():
    parser = argparse.ArgumentParser(
        description="Enhance the local contrast of one channel of an OME-Zarr image inside a mask "
                    "with tapenade, and append it as a new channel."
    )
    parser.add_argument("--input", required=True, type=Path, help="Input OME-Zarr image.")
    parser.add_argument("--mask", required=True, type=Path,
                        help="Mask OME-Zarr (label image, non-zero = mask), e.g. from TAPENADE_MASK.")
    parser.add_argument("--output", required=True, type=Path,
                        help="Output OME-Zarr: every channel of the input plus the enhanced one.")
    parser.add_argument("--channel", default="DAPI",
                        help="Channel to enhance: its name or its index. Default: DAPI.")
    parser.add_argument("--level", type=int, default=0,
                        help="Pyramid level the enhancement is computed at. Default: 0.")
    parser.add_argument("--box_size", type=int, default=10,
                        help="Half-size of the local boxes, in pixels of --level (boxes of "
                             "2 * box_size + 1). Default: 10.")
    parser.add_argument("--perc_low", type=float, default=1.0,
                        help="Low percentile (0-100), mapped to 0. Default: 1.")
    parser.add_argument("--perc_high", type=float, default=99.0,
                        help="High percentile (0-100), mapped to 1. Default: 99.")
    parser.add_argument("--suffix", default="_enhanced",
                        help="Suffix of the new channel's name. Default: _enhanced.")
    return parser.parse_args()


def nearest_resize(mask, shape, axes):
    """Nearest-neighbour resize of ``mask`` to ``shape`` by pixel centres; t is never resized."""
    if mask.shape == tuple(shape):
        return mask
    index = []
    for ax, n_in, n_out in zip(axes, mask.shape, shape):
        if ax == "t":
            if n_in != n_out:
                raise ValueError(f"The mask and the image have different timepoints ({n_in} vs {n_out}).")
            index.append(np.arange(n_in))
        else:
            idx = np.floor((np.arange(n_out) + 0.5) * n_in / n_out).astype(np.int64)
            index.append(np.minimum(idx, n_in - 1))
    return mask[np.ix_(*index)]


def linear_resize(array, shape, axes):
    """Linear resize to ``shape``, anti-aliased where it shrinks; t is never resized."""
    if array.shape == tuple(shape):
        return array
    kwargs = dict(order=1, preserve_range=True,
                  anti_aliasing=any(n_out < n_in for n_in, n_out in zip(array.shape, shape)))
    if "t" not in axes:
        return resize(array, shape, **kwargs).astype(np.float32)
    ti = axes.index("t")
    frame_shape = tuple(n for i, n in enumerate(shape) if i != ti)
    return np.stack([resize(np.take(array, t, axis=ti), frame_shape, **kwargs).astype(np.float32)
                     for t in range(array.shape[ti])], axis=ti)


def to_dtype(unit, dtype):
    """[0, 1] values in ``dtype``: scaled to the full range of an integer type."""
    dtype = np.dtype(dtype)
    if np.issubdtype(dtype, np.integer):
        top = np.iinfo(dtype).max
        return np.rint(np.clip(unit, 0.0, 1.0) * top).astype(dtype)
    return unit.astype(dtype)


def mask_at(mask_image, shape, axes):
    """The mask (bool) at ``shape``: the mask level of that shape, else its finest level resized."""
    for level in mask_image.data:
        if tuple(level.shape) == tuple(shape):
            return np.asarray(level) != 0
    return nearest_resize(np.asarray(mask_image.data[0]) != 0, shape, axes)


def main():
    args = parse_args()

    for other in (args.input, args.mask):
        if args.output.exists() and os.path.realpath(args.output) == os.path.realpath(other):
            sys.exit(f"tapenade_local_contrast: error: the output {args.output} is an input ({other}).")

    image = mm.ZarrManager(str(args.input), mode="r")
    mask_image = mm.ZarrManager(str(args.mask), mode="r")
    metadata = copy.deepcopy(image.metadata)
    axes = metadata_axes(metadata)
    mask_axes = metadata_axes(mask_image.metadata)
    data_levels = [da.asarray(level) for level in image.data]
    n_levels = len(data_levels)

    if "c" not in axes:  # one channel: give it a channel axis (after t), to add the enhanced one next to it
        c_axis = 1 if axes.startswith("t") else 0
        data_levels = [da.expand_dims(level, axis=c_axis) for level in data_levels]
        axes = axes[:c_axis] + "c" + axes[c_axis:]
        metadata["axes"] = axes
    c_axis = axes.index("c")
    n_channels = int(data_levels[0].shape[c_axis])
    names = list(metadata.get("channel_names") or [])

    try:
        c = resolve_channel(args.channel, names, n_channels)
    except ValueError as error:
        sys.exit(f"tapenade_local_contrast: error: {error}")
    if not 0 <= args.level < n_levels:
        sys.exit(f"tapenade_local_contrast: error: level {args.level} is out of range for an image with "
                 f"{n_levels} level(s).")
    if "c" in mask_axes:
        sys.exit(f"tapenade_local_contrast: error: the mask has a channel axis (axes {mask_axes}).")
    out_axes = axes.replace("c", "")
    if mask_axes != out_axes:
        sys.exit(f"tapenade_local_contrast: error: the mask's axes ({mask_axes}) do not match the image's "
                 f"without channels ({out_axes}).")

    if not names:  # name every channel, so the enhanced one can be picked by name downstream
        names = [f"channel_{i}" for i in range(n_channels)]
    channel_name = names[c]
    new_name = f"{channel_name}{args.suffix}"
    if new_name in names:
        sys.exit(f"tapenade_local_contrast: error: the image already has a channel {new_name!r}.")

    # The enhancement, at --level, one timepoint at a time.
    data = da.take(data_levels[args.level], c, axis=c_axis)
    shape = tuple(data.shape)
    mask = mask_at(mask_image, shape, out_axes)
    n_t = shape[0] if "t" in out_axes else 1
    frames = []
    for t in range(n_t):
        frame = np.asarray(data[t] if "t" in out_axes else data)
        frame_mask = mask[t] if "t" in out_axes else mask
        if not frame_mask.any():
            sys.exit(f"tapenade_local_contrast: error: the mask is empty at timepoint {t}.")
        print(f"Channel {channel_name}, level {args.level}, timepoint {t}: shape {frame.shape}, "
              f"{int(frame_mask.sum())} mask voxels, enhancing (box_size {args.box_size}, "
              f"percentiles {args.perc_low:g}-{args.perc_high:g})", flush=True)
        enhanced = local_contrast_enhancement(frame, box_size=args.box_size, perc_low=args.perc_low,
                                              perc_high=args.perc_high, mask=frame_mask, n_jobs=1)
        frames.append(np.asarray(enhanced, dtype=np.float32))
        del enhanced
    canonical = np.stack(frames, axis=0) if "t" in out_axes else frames[0]
    del frames

    # Every level: the input's channels, plus the enhanced channel resized to the level.
    dtype = data_levels[0].dtype
    out_levels = []
    for k, level in enumerate(data_levels):
        target = tuple(n for i, n in enumerate(level.shape) if i != c_axis)
        unit = canonical if k == args.level else linear_resize(canonical, target, out_axes)
        channel = np.expand_dims(to_dtype(unit, dtype), axis=c_axis)
        chunks = tuple(1 if i == c_axis else int(ch[0]) for i, ch in enumerate(level.chunks))
        out_levels.append(da.concatenate([level, da.from_array(channel, chunks=chunks)], axis=c_axis))

    metadata["channel_names"] = names + [new_name]
    colors = list(metadata.get("channel_colors") or [])
    if colors:
        metadata["channel_colors"] = colors + [colors[c] if c < len(colors) else "FFFFFF"]
    metadata.pop("display_windows", None)
    metadata["data_type"] = "intensity"
    metadata["size"] = [tuple(int(n) for n in level.shape) for level in out_levels]
    metadata["chunksize"] = [tuple(int(ch[0]) for ch in level.chunks) for level in out_levels]
    metadata["dtype"] = str(dtype)

    fmt = int(image.metadata.get("zarr_format") or 3)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    mm.ArrayManager(out_levels, metadata).to_zarr(
        str(args.output), zarr_format=fmt, ngff_version="0.4" if fmt == 2 else "0.5",
        drop_singleton=False, overwrite=True, progress=False,
    )

    record = {
        "channel": channel_name,
        "channel_index": int(c),
        "output_channel": new_name,
        "output_channel_index": len(names),
        "level": int(args.level),
        "box_size": int(args.box_size),
        "perc_low": float(args.perc_low),
        "perc_high": float(args.perc_high),
        "mask": os.path.realpath(args.mask),
        "stored_as": f"[0, 1] scaled to {dtype}" if np.issubdtype(dtype, np.integer) else str(dtype),
        "tapenade": version("tapenade"),
        "zarrsmith": version("zarrsmith"),
    }
    zarr.open_group(str(args.output), mode="r+").attrs["tapenade_local_contrast"] = record
    print(f"Wrote {args.output}: channels {metadata['channel_names']}, {len(out_levels)} level(s)")


if __name__ == "__main__":
    main()
