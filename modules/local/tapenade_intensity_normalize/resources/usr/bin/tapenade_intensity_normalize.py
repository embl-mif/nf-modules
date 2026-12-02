#!/usr/bin/env python3

"""
Correct the intensity loss with depth of the channels of an OME-Zarr image against a reference
channel (default "DAPI"), with tapenade's `normalize_intensity`, and write the corrected channels
as a float32 OME-Zarr, NaN outside the mask.

For every corrected channel, tapenade raises the reference to a per-wavelength power
(405: 1.0, 488: 0.82, 555: 0.51, 647: 0.47; none: 1.0), smooths it with a Gaussian of `sigma`
voxels averaged over the labelled voxels (cells; the mask when no labels are given) inside the
mask, divides the channel by it, and rescales the result so that its median around the brightest
plane of the normalised reference matches the median of the raw channel around the brightest
plane of the reference (+- `width` planes). The reference channel itself can be corrected too
(as a check: it should come out flat along z).

Optionally (--smooth_channels), a corrected channel is also written smoothed, as an extra channel
`<channel><smooth_suffix>` (default `C1_blurred`) after the corrected ones: a Gaussian of
--smooth_sigma voxels (one for all, or one per smoothed channel) averaged over the valid (non-NaN,
i.e. masked) voxels only, NaN outside the mask, per timepoint (the masked smoothing the per-cell
quantification of the gastruloid analysis applies to C1 before measuring it).

Computed once, at --level, one timepoint at a time, on the mask and labels at that level (the
level of the same shape, else the finest level resized with nearest neighbour). The other pyramid
levels are the corrected channels resized linearly (anti-aliased where they shrink), averaged over
valid voxels only, and NaN outside the mask of that level. The output keeps the image's voxel
sizes, units, translations, chunks and zarr format (v2 -> NGFF 0.4, v3 -> NGFF 0.5), and the
channel names; the settings are recorded in its attributes (`tapenade_intensity_normalize`).
"""

import argparse
import copy
import os
import re
import sys
from importlib.metadata import version
from pathlib import Path

import dask.array as da
import numpy as np
import zarr
import zarrsmith.microscope_manager as mm
from scipy.ndimage import gaussian_filter
from skimage.transform import resize
from tapenade.preprocessing import normalize_intensity
from zarrsmith.utils.axes import metadata_axes
from zarrsmith.utils.labels import resolve_channel

# The wavelengths tapenade has a coefficient for (it refuses any other).
WAVELENGTHS = (405, 488, 555, 647)
NONE_TOKENS = ("", "none", "null", "nan", "-")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Correct the intensity of the channels of an OME-Zarr image along z against a "
                    "reference channel with tapenade, inside a mask."
    )
    parser.add_argument("--input", required=True, type=Path, help="Input OME-Zarr image.")
    parser.add_argument("--mask", required=True, type=Path,
                        help="Mask OME-Zarr (non-zero = mask), e.g. from TAPENADE_MASK.")
    parser.add_argument("--labels", type=Path, default=None,
                        help="Optional label OME-Zarr (e.g. Cellpose nuclei): the reference is averaged "
                             "over the labelled voxels only. Default: over the whole mask.")
    parser.add_argument("--output", required=True, type=Path, help="Output OME-Zarr (float32).")
    parser.add_argument("--reference_channel", default="DAPI",
                        help="Reference channel: its name or its index. Default: DAPI.")
    parser.add_argument("--channels", default=None,
                        help="Channels to correct and write, by name or index, separated by ';' or ','. "
                             "Default: every channel, the reference included.")
    parser.add_argument("--wavelengths", default=None,
                        help="Excitation wavelength (405, 488, 555, 647, or none) of each channel: one "
                             "value per channel of the image in order ('647;555;488;405'), or "
                             "channel=wavelength pairs ('C1=647;DAPI=405'). A channel without one gets "
                             "no power (as 405). Default: none for every channel.")
    parser.add_argument("--level", type=int, default=0,
                        help="Pyramid level the correction is computed at. Default: 0.")
    parser.add_argument("--sigma", type=float, default=20.0,
                        help="Sigma of the Gaussian smoothing of the reference, in voxels of --level. "
                             "Default: 20.")
    parser.add_argument("--width", type=int, default=3,
                        help="Planes around the brightest plane used to rescale (z - width .. "
                             "z + width - 1). Default: 3.")
    parser.add_argument("--smooth_channels", default=None,
                        help="Corrected channels also written smoothed, as extra channels named "
                             "<channel><smooth_suffix>, by name or index, separated by ';' or ','. "
                             "Default: none.")
    parser.add_argument("--smooth_sigma", default="1",
                        help="Sigma of the masked Gaussian smoothing, in voxels of --level: one value for "
                             "every channel of --smooth_channels, or one per channel, in the same order, "
                             "separated by ';' or ','. Default: 1.")
    parser.add_argument("--smooth_suffix", default="_blurred",
                        help="Suffix of the smoothed channels' names. Default: _blurred.")
    return parser.parse_args()


def fail(message):
    sys.exit(f"tapenade_intensity_normalize: error: {message}")


def masked_gaussian(image, sigma):
    """Gaussian of ``sigma`` voxels of a 3D ``image`` averaged over its finite voxels only, NaN
    elsewhere (the gastruloid quantification's masked_gaussian_filter)."""
    valid = np.isfinite(image).astype(np.float32)
    blurred = gaussian_filter(np.nan_to_num(image, nan=0.0) * valid, sigma=sigma)
    weights = gaussian_filter(valid, sigma=sigma)
    result = blurred / (weights + 1e-8)
    result[valid == 0] = np.nan
    return result.astype(np.float32, copy=False)


def channel_tokens(text):
    """Channel names or indices separated by ';' or ',' (names may hold spaces)."""
    return [t.strip() for t in re.split(r"[;,]", text) if t.strip()]


def parse_wavelengths(text, names, n_channels):
    """Wavelength (int or None) of every channel of the image."""
    result = [None] * n_channels
    if text is None or not text.strip():
        return result

    def value(token):
        token = token.strip()
        if token.lower() in NONE_TOKENS:
            return None
        try:
            wavelength = int(float(token))
        except ValueError:
            fail(f"invalid wavelength {token!r}: use one of {WAVELENGTHS} or none.")
        if wavelength not in WAVELENGTHS:
            fail(f"tapenade has no coefficient for wavelength {wavelength}: use one of {WAVELENGTHS} or none.")
        return wavelength

    if "=" in text:
        for pair in channel_tokens(text):
            if "=" not in pair:
                fail(f"invalid wavelength pair {pair!r}: use channel=wavelength.")
            key, wl = pair.rsplit("=", 1)
            try:
                result[resolve_channel(key.strip(), names, n_channels)] = value(wl)
            except ValueError as error:
                fail(str(error))
    else:
        values = [t for t in re.split(r"[;,\s]+", text.strip()) if t]
        if len(values) != n_channels:
            fail(f"{len(values)} wavelength(s) given for {n_channels} channel(s): give one per channel, "
                 "or channel=wavelength pairs.")
        result = [value(v) for v in values]
    return result


def parse_smooth_sigmas(text, n_smooth):
    """Sigma of every smoothed channel, in their order: one value for all, or one per channel."""
    sigmas = []
    for token in (t for t in re.split(r"[;,\s]+", text.strip()) if t):
        try:
            sigma = float(token)
        except ValueError:
            fail(f"invalid --smooth_sigma value {token!r}: use numbers separated by ';' or ','.")
        if not (np.isfinite(sigma) and sigma > 0):
            fail(f"invalid --smooth_sigma value {token!r}: it must be positive.")
        sigmas.append(sigma)
    if len(sigmas) == 1:
        return sigmas * n_smooth
    if len(sigmas) != n_smooth:
        fail(f"{len(sigmas)} --smooth_sigma value(s) given for {n_smooth} smoothed channel(s): give one "
             "per channel of --smooth_channels, or a single one for all.")
    return sigmas


def nearest_resize(array, shape, axes):
    """Nearest-neighbour resize by pixel centres; t is never resized."""
    if array.shape == tuple(shape):
        return array
    index = []
    for ax, n_in, n_out in zip(axes, array.shape, shape):
        if ax == "t":
            if n_in != n_out:
                raise ValueError(f"Different timepoints ({n_in} vs {n_out}).")
            index.append(np.arange(n_in))
        else:
            idx = np.floor((np.arange(n_out) + 0.5) * n_in / n_out).astype(np.int64)
            index.append(np.minimum(idx, n_in - 1))
    return array[np.ix_(*index)]


def linear_resize(array, shape, axes):
    """Linear resize, anti-aliased where it shrinks; t is never resized."""
    if array.shape == tuple(shape):
        return array.astype(np.float32, copy=False)
    kwargs = dict(order=1, preserve_range=True,
                  anti_aliasing=any(n_out < n_in for n_in, n_out in zip(array.shape, shape)))
    if "t" not in axes:
        return resize(array, shape, **kwargs).astype(np.float32)
    ti = axes.index("t")
    frame_shape = tuple(n for i, n in enumerate(shape) if i != ti)
    return np.stack([resize(np.take(array, t, axis=ti), frame_shape, **kwargs).astype(np.float32)
                     for t in range(array.shape[ti])], axis=ti)


def valid_resize(values, shape, mask, axes):
    """``values`` (NaN = invalid) resized linearly over its valid voxels only, NaN outside ``mask``."""
    if values.shape == tuple(shape):
        return np.where(mask, values, np.nan).astype(np.float32)
    valid = np.isfinite(values)
    num = linear_resize(np.where(valid, values, 0.0).astype(np.float32), shape, axes)
    den = linear_resize(valid.astype(np.float32), shape, axes)
    out = np.full(shape, np.nan, dtype=np.float32)
    ok = mask & (den > 1e-6)
    out[ok] = num[ok] / den[ok]
    return out


def bool_at(labels, shape, axes):
    """A label image (from open_labels) as booleans (non-zero) at ``shape``: its level of that
    shape, else its finest level resized with nearest neighbour."""
    image, adapt = labels
    for level in image.data:
        level = adapt(da.asarray(level))
        if tuple(level.shape) == tuple(shape):
            return np.asarray(level) != 0
    return nearest_resize(np.asarray(adapt(da.asarray(image.data[0]))) != 0, shape, axes)


def open_labels(path, out_axes, n_t, what):
    """(image, adapt): a label image, and how to bring its arrays to the image's axes without
    channels. A time axis of 1 may be missing on either side (e.g. merged Cellpose labels are zyx
    while a converted image keeps t = 1); t is always the first axis."""
    image = mm.ZarrManager(str(path), mode="r")
    axes = metadata_axes(image.metadata)
    if axes == out_axes:
        return image, (lambda array: array)
    if "t" in out_axes and axes == out_axes.replace("t", "") and n_t == 1:
        return image, (lambda array: array[None])
    if "t" in axes and axes.replace("t", "") == out_axes and int(image.data[0].shape[axes.index("t")]) == 1:
        return image, (lambda array: array[0])
    fail(f"the {what}'s axes ({axes}) do not match the image's without channels ({out_axes})"
         + (f", which has {n_t} timepoints" if "t" in out_axes else "") + ".")


def main():
    args = parse_args()

    for other in (args.input, args.mask, args.labels):
        if other is not None and args.output.exists() and os.path.realpath(args.output) == os.path.realpath(other):
            fail(f"the output {args.output} is an input ({other}).")

    image = mm.ZarrManager(str(args.input), mode="r")
    metadata = copy.deepcopy(image.metadata)
    axes = metadata_axes(metadata)
    has_c = "c" in axes
    out_axes = axes.replace("c", "")
    spatial = out_axes.replace("t", "")
    if spatial != "zyx":
        fail(f"the correction is along z of 3D images: the image has spatial axes {spatial!r}.")
    data_levels = [da.asarray(level) for level in image.data]
    n_levels = len(data_levels)
    if not 0 <= args.level < n_levels:
        fail(f"level {args.level} is out of range for an image with {n_levels} level(s).")

    c_axis = axes.index("c") if has_c else None
    n_channels = int(data_levels[0].shape[c_axis]) if has_c else 1
    names = list(metadata.get("channel_names") or [])
    label_of = lambda i: names[i] if i < len(names) else str(i)

    try:
        ref = resolve_channel(args.reference_channel, names, n_channels)
        channels = ([resolve_channel(t, names, n_channels) for t in channel_tokens(args.channels)]
                    if args.channels else list(range(n_channels)))
        smooth = ([resolve_channel(t, names, n_channels) for t in channel_tokens(args.smooth_channels)]
                  if args.smooth_channels else [])
    except ValueError as error:
        fail(str(error))
    if not channels:
        fail("no channel to correct.")
    for s in smooth:
        if s not in channels:
            fail(f"channel {label_of(s)} is smoothed but not corrected: add it to the corrected channels.")
    smooth_sigmas = parse_smooth_sigmas(args.smooth_sigma, len(smooth))
    wavelengths = parse_wavelengths(args.wavelengths, names, n_channels)
    if all(w is None for w in wavelengths):
        print("WARNING: no wavelengths given: the reference is used without a per-wavelength power "
              "for every channel.", flush=True)

    image_t = int(data_levels[0].shape[axes.index("t")]) if "t" in axes else 1
    mask_image = open_labels(args.mask, out_axes, image_t, "mask")
    labels_image = open_labels(args.labels, out_axes, image_t, "labels") if args.labels else None

    def channel_at(level, c):
        return da.take(level, c, axis=c_axis) if has_c else level

    # The correction, at --level, one timepoint at a time.
    shape = tuple(channel_at(data_levels[args.level], 0).shape)
    mask = bool_at(mask_image, shape, out_axes)
    labels = bool_at(labels_image, shape, out_axes) if labels_image is not None else None
    n_t = shape[0] if "t" in out_axes else 1
    frame_of = lambda array, t: array[t] if "t" in out_axes else array

    corrected = {c: [] for c in channels}
    for t in range(n_t):
        frame_mask = frame_of(mask, t)
        frame_labels = frame_of(labels, t) if labels is not None else None
        if not frame_mask.any():
            fail(f"the mask is empty at timepoint {t}.")
        if frame_labels is not None and not (frame_labels & frame_mask).any():
            fail(f"no labelled voxel inside the mask at timepoint {t}.")
        reference = np.asarray(frame_of(channel_at(data_levels[args.level], ref), t), dtype=np.float32)
        for c in channels:
            print(f"Level {args.level}, timepoint {t}: correcting {label_of(c)} (wavelength "
                  f"{wavelengths[c]}) against {label_of(ref)}, sigma {args.sigma:g}, width {args.width}",
                  flush=True)
            array = (reference if c == ref
                     else np.asarray(frame_of(channel_at(data_levels[args.level], c), t), dtype=np.float32))
            result = normalize_intensity(array, reference, sigma=args.sigma, mask=frame_mask,
                                         labels=frame_labels, image_wavelength=wavelengths[c],
                                         width=args.width, n_jobs=1)
            corrected[c].append(np.where(frame_mask, np.asarray(result, dtype=np.float32), np.nan))
            del result
    stack_t = lambda frames: np.stack(frames, axis=0) if "t" in out_axes else frames[0]
    colors = list(metadata.get("channel_colors") or [])
    color_of = lambda i: colors[i] if i < len(colors) else "FFFFFF"
    # The output channels: (name, colour, array at --level), the corrected ones, then the smoothed ones.
    outputs = [(label_of(c), color_of(c), stack_t(corrected[c])) for c in channels]
    del corrected
    by_index = dict(zip(channels, outputs))
    for s, sigma in zip(smooth, smooth_sigmas):
        name, color, array = by_index[s]
        smoothed_name = f"{name}{args.smooth_suffix}"
        if smoothed_name in [n for n, _, _ in outputs]:
            fail(f"the smoothed channel {smoothed_name!r} has the name of another channel.")
        print(f"Level {args.level}: smoothing {name} (masked Gaussian, sigma {sigma:g}) "
              f"-> {smoothed_name}", flush=True)
        frames = [masked_gaussian(frame_of(array, t), sigma) for t in range(n_t)]
        outputs.append((smoothed_name, color, stack_t(frames)))

    # An image without a channel axis gets one when it is written with smoothed channels.
    out_has_c = has_c or len(outputs) > 1
    out_c_axis = c_axis if has_c else ((1 if axes.startswith("t") else 0) if out_has_c else None)
    if out_has_c and not has_c:
        metadata["axes"] = axes[:out_c_axis] + "c" + axes[out_c_axis:]

    # Every level: the output channels resized to it, NaN outside its mask.
    out_levels = []
    for k, level in enumerate(data_levels):
        target = tuple(channel_at(level, 0).shape)
        mask_k = mask if k == args.level else bool_at(mask_image, target, out_axes)
        arrays = [array if k == args.level else valid_resize(array, target, mask_k, out_axes)
                  for _, _, array in outputs]
        stacked = np.stack(arrays, axis=out_c_axis) if out_has_c else arrays[0]
        level_chunks = [int(ch[0]) for ch in level.chunks]
        if out_has_c and not has_c:
            level_chunks.insert(out_c_axis, 1)
        chunks = tuple(1 if i == out_c_axis else n for i, n in enumerate(level_chunks))
        out_levels.append(da.from_array(stacked, chunks=chunks))

    if out_has_c:
        metadata["channel_names"] = [name for name, _, _ in outputs]
        metadata["channel_colors"] = [color for _, color, _ in outputs]
    metadata.pop("display_windows", None)
    # The image's shards are sized for its dtype (e.g. uint16): ZarrSmith sizes new ones for float32.
    metadata.pop("shards", None)
    metadata["data_type"] = "intensity"
    metadata["size"] = [tuple(int(n) for n in level.shape) for level in out_levels]
    metadata["chunksize"] = [tuple(int(ch[0]) for ch in level.chunks) for level in out_levels]
    metadata["dtype"] = "float32"

    fmt = int(image.metadata.get("zarr_format") or 3)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    mm.ArrayManager(out_levels, metadata).to_zarr(
        str(args.output), zarr_format=fmt, ngff_version="0.4" if fmt == 2 else "0.5",
        drop_singleton=False, overwrite=True, progress=False,
    )

    record = {
        "reference_channel": label_of(ref),
        "channels": [label_of(c) for c in channels],
        "wavelengths": {label_of(c): wavelengths[c] for c in channels},
        "smoothed": {f"{label_of(s)}{args.smooth_suffix}": {"channel": label_of(s),
                                                             "sigma": sigma,
                                                             "method": "masked gaussian (valid voxels)"}
                     for s, sigma in zip(smooth, smooth_sigmas)},
        "output_channels": [name for name, _, _ in outputs],
        "level": int(args.level),
        "sigma": float(args.sigma),
        "width": int(args.width),
        "mask": os.path.realpath(args.mask),
        "labels": os.path.realpath(args.labels) if args.labels else None,
        "outside_mask": "NaN",
        "tapenade": version("tapenade"),
        "zarrsmith": version("zarrsmith"),
    }
    zarr.open_group(str(args.output), mode="r+").attrs["tapenade_intensity_normalize"] = record
    print(f"Wrote {args.output}: channels {record['output_channels']}, {len(out_levels)} level(s)")


if __name__ == "__main__":
    main()
