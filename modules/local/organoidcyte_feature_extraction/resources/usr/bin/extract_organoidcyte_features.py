#!/usr/bin/env python3

"""
Load an intensity OME-Zarr and a label OME-Zarr with ZarrSmith, measure every
label with skimage.measure.regionprops (a base property set, plus any
user-requested structural and/or per-channel intensity properties), and
write the resulting feature table as a single CSV.

Per channel, the base intensity set is mean/min/max, the standard deviation
("std_intensity"), the coefficient of variation ("cv_intensity" = std/mean)
and the requested percentiles ("p25_intensity", "p75_intensity" by default)
of each label's pixel intensities.

Each label also gets a local background: the unlabelled (label 0) pixels
within --background-radius times its own equivalent radius of its edge.
Every label's ring is measured on its own, so the rings of nearby labels can
overlap and share background pixels; pixels of any label are never part of
a ring. Per channel, the
background median and standard deviation are written, together with the
signal-to-background ratio ("sbr_intensity" = mean / background median) and
the signal-to-noise ratio ("snr_intensity" = (mean - background median) /
background std).

The images are never loaded whole: the labels are first scanned block by block
for their bounding boxes, then measured in groups of nearby labels, reading only
the region around each group. The values do not depend on the grouping.
"""

import argparse
import itertools
import math
import os
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import zarrsmith.microscope_manager as mm
from scipy import ndimage
from skimage.measure import regionprops_table

# Shape/geometry properties always measured (when supported for the label
# image's dimensionality). "perimeter"/"orientation" are 2D-only in skimage
# and are used to derive "form_factor" (4*pi*area/perimeter^2).
BASE_STRUCTURAL_PROPERTIES_2D = (
    "label", "area", "bbox", "centroid", "perimeter", "orientation",
    "eccentricity", "solidity", "extent",
    "major_axis_length", "minor_axis_length",
)
BASE_STRUCTURAL_PROPERTIES_ND = (
    "label", "area", "bbox", "centroid", "solidity", "extent",
)

BASE_INTENSITY_PROPERTIES = ("label", "mean_intensity", "min_intensity", "max_intensity")

# Per-channel statistics always measured, keyed by every name (old and new
# skimage spelling) a user might also pass in --extra-intensity-properties,
# mapped to the column that already holds it. Requesting one of these again
# would duplicate a column, so it is skipped. The std is not part of
# BASE_INTENSITY_PROPERTIES: it is always added by measure_intensity through
# the pixel_std_intensity extra function.
ALREADY_MEASURED_INTENSITY_PROPERTIES = {
    "mean_intensity": "mean_intensity",
    "intensity_mean": "mean_intensity",
    "min_intensity": "min_intensity",
    "intensity_min": "min_intensity",
    "max_intensity": "max_intensity",
    "intensity_max": "max_intensity",
    "std_intensity": "std_intensity",
    "intensity_std": "std_intensity",
}

# Percentiles of each label's pixel intensities measured per channel when
# --intensity-percentiles is not given.
DEFAULT_INTENSITY_PERCENTILES = "25,75"

# Width, in multiples of each label's own equivalent radius, of the ring of
# unlabelled pixels around it used as its local background.
DEFAULT_BACKGROUND_RADIUS = 5.0

# Block size (z, y, x) used to scan the labels and to group them: labels whose
# bounding box is centred in the same block are measured together.
BLOCK_SHAPE = (256, 1024, 1024)

# Label ids below this are looked up in an array indexed by id; above it, with a
# (slower) binary search that does not depend on the largest id.
MAX_LOOKUP_ID = 2**27

# Labels whose background crop has more voxels than this are measured one at a
# time: the distance transform needs tens of bytes per voxel of the crop.
LARGE_CROP_VOXELS = 64_000_000

# regionprops columns holding image coordinates, which regionprops gives
# relative to the region it is run on.
COORDINATE_COLUMN = re.compile(
    r"(?:bbox|centroid|weighted_centroid|centroid_weighted|BoundingBox|Centroid|WeightedCentroid)-(\d+)(?:_|$)"
)
COORDINATE_LIST_COLUMN = re.compile(r"(?:coords|coords_scaled|Coordinates)(?:_|$)")
SLICE_COLUMN = re.compile(r"(?:slice|Slice)(?:_|$)")


def pixel_std_intensity(regionmask: np.ndarray, intensity_image: np.ndarray) -> float:
    """Population standard deviation (ddof=0) of the label's pixel intensities.

    Named so it cannot collide with a skimage property: skimage >= 0.26 has a
    deprecated "std_intensity" alias that would shadow a custom function of
    that name. The column is renamed to "std_intensity" in measure_intensity.
    """
    return float(np.std(intensity_image[regionmask]))


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Measure skimage regionprops for every label of a label OME-Zarr, "
            "against every channel of an intensity OME-Zarr, and write the "
            "features to a CSV."
        )
    )
    # a str, not a Path: a remote address (https://, s3://, gs://) must keep its "//"
    parser.add_argument("--intensity", required=True, type=str,
                        help="Intensity OME-Zarr: a local path, or https://, s3:// or gs:// (ZarrSmith after 0.7.0).")
    parser.add_argument("--storage-options", type=str, default=None,
                        help='JSON fsspec options of a remote intensity image, e.g. \'{"profile": "lab"}\'. '
                             "Credentials are refused: set them in the environment or a profile.")
    parser.add_argument("--labels", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--intensity-resolution-level", type=int, default=0)
    parser.add_argument("--labels-resolution-level", type=int, default=0)
    parser.add_argument(
        "--channels",
        type=str,
        default=None,
        help=(
            "Comma/semicolon/whitespace-separated intensity channel indices "
            "to measure. Defaults to every channel."
        ),
    )
    parser.add_argument(
        "--extra-properties",
        type=str,
        default=None,
        help=(
            "Comma/semicolon/whitespace-separated extra skimage.measure."
            "regionprops properties to add to the base structural set "
            "(measured once per label, not per channel)."
        ),
    )
    parser.add_argument(
        "--extra-intensity-properties",
        type=str,
        default=None,
        help=(
            "Comma/semicolon/whitespace-separated extra skimage.measure."
            "regionprops properties that require an intensity image, "
            "measured once per requested channel (e.g. 'weighted_centroid')."
        ),
    )
    parser.add_argument(
        "--intensity-percentiles",
        type=str,
        default=DEFAULT_INTENSITY_PERCENTILES,
        help=(
            "Comma/semicolon/whitespace-separated percentiles (0-100) of each "
            "label's pixel intensities to measure per channel, written as "
            "'p<percentile>_intensity_<channel>' (e.g. '5,25,50,75,95'). "
            f"Defaults to '{DEFAULT_INTENSITY_PERCENTILES}'."
        ),
    )
    parser.add_argument(
        "--background-radius",
        type=float,
        default=DEFAULT_BACKGROUND_RADIUS,
        help=(
            "Width of the ring of unlabelled (label 0) pixels around each "
            "label used as its local background for the bg_*, sbr_intensity "
            "and snr_intensity columns, in multiples of the label's "
            "equivalent radius (the radius of a circle/sphere of the same "
            "area/volume). 0 disables these columns. Defaults to "
            f"{DEFAULT_BACKGROUND_RADIUS:g} cell radii."
        ),
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=None,
        help="Threads used to measure the background rings. Defaults to the CPUs available to the process.",
    )
    parser.add_argument("--dataset-id", type=str, default=None)
    return parser.parse_args()


def available_cpus() -> int:
    # sched_getaffinity respects cgroup/cpuset limits (e.g. SLURM); it is not
    # available on every platform.
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0))
    return os.cpu_count() or 1


def parse_token_list(text: str | None) -> list[str]:
    if not text:
        return []
    return [token for token in re.split(r"[;,\s]+", text.strip()) if token]


def parse_int_list(text: str | None) -> list[int]:
    tokens = parse_token_list(text)
    try:
        return [int(token) for token in tokens]
    except ValueError as exc:
        raise ValueError(
            f"Invalid channel list '{text}'. Expected integer channel "
            "indices separated by comma, semicolon, or whitespace."
        ) from exc


def parse_percentile_list(text: str | None) -> list[float]:
    tokens = parse_token_list(text)
    try:
        values = [float(token) for token in tokens]
    except ValueError as exc:
        raise ValueError(
            f"Invalid percentile list '{text}'. Expected numbers between 0 "
            "and 100 separated by comma, semicolon, or whitespace."
        ) from exc
    for value in values:
        if not 0 <= value <= 100:
            raise ValueError(f"Percentile {value:g} is out of range; expected a value between 0 and 100")
    return sorted(set(values))


def drop_already_measured(extra_intensity_properties: list[str]) -> list[str]:
    kept = []
    for prop in extra_intensity_properties:
        existing = ALREADY_MEASURED_INTENSITY_PROPERTIES.get(prop)
        if existing:
            print(f"Skipping extra intensity property '{prop}': already measured as {existing}")
        elif prop not in kept:
            kept.append(prop)
    return kept


def percentile_column_name(percentile: float) -> str:
    # 25 -> "p25_intensity", 2.5 -> "p2_5_intensity" (no "." so the name stays
    # usable in zarrsmith_filter's "property:min:max" expressions).
    text = np.format_float_positional(percentile, trim="-")
    return f"p{text.replace('.', '_')}_intensity"


def safe_divide(numerator: pd.Series, denominator: pd.Series) -> pd.Series:
    """numerator / denominator, NaN where the denominator is 0 or NaN."""
    return numerator / denominator.where(denominator != 0)


def equivalent_radius(area: np.ndarray, ndim: int) -> np.ndarray:
    """Radius of the ndim-ball whose volume is `area` pixels."""
    unit_ball_volume = math.pi ** (ndim / 2) / math.gamma(ndim / 2 + 1)
    return (area / unit_ball_volume) ** (1 / ndim)


def positive_ids(label_image: np.ndarray) -> np.ndarray:
    """Sorted label ids (> 0) present in `label_image`."""
    if not label_image.size:
        return np.empty(0, dtype=np.int64)
    max_label = int(label_image.max())
    if label_image.dtype.kind in "iu" and max_label < MAX_LOOKUP_ID and label_image.min() >= 0:
        present = np.zeros(max_label + 1, dtype=bool)
        for plane in label_image:
            present[plane] = True
        ids = np.flatnonzero(present)
    else:
        ids = np.unique(label_image)
    return ids[ids > 0].astype(np.int64)


def relabel(label_image: np.ndarray, ids: np.ndarray) -> np.ndarray:
    """Image with label ids[k] replaced by k + 1 and every other value by 0.

    `ids` must be sorted.
    """
    out = np.zeros(label_image.shape, dtype=np.int32)
    if not len(ids) or not label_image.size:
        return out
    max_label = int(label_image.max())
    use_lookup = label_image.dtype.kind in "iu" and max_label < MAX_LOOKUP_ID and label_image.min() >= 0
    if use_lookup:
        lookup = np.zeros(max(max_label, int(ids[-1])) + 1, dtype=np.int32)
        lookup[ids] = np.arange(1, len(ids) + 1, dtype=np.int32)
    # Plane by plane: indexing needs a temporary of 8 bytes per pixel.
    for k, plane in enumerate(label_image):
        if use_lookup:
            out[k] = lookup[plane]
        else:
            position = np.minimum(np.searchsorted(ids, plane), len(ids) - 1)
            out[k] = np.where(ids[position] == plane, position + 1, 0)
    return out


def iter_blocks(shape: tuple[int, ...]):
    """Slices of the blocks of BLOCK_SHAPE that cover an image of `shape`."""
    block_shape = BLOCK_SHAPE[-len(shape):]
    starts = [range(0, size, block) for size, block in zip(shape, block_shape)]
    for corner in itertools.product(*starts):
        yield tuple(slice(lo, min(lo + block, size)) for lo, block, size in zip(corner, block_shape, shape))


def scan_labels(read_labels, shape: tuple[int, ...]) -> pd.DataFrame:
    """Area and bounding box ("bbox-*", as regionprops) of every label, by increasing label.

    `read_labels(region)` reads the labels of a tuple of slices. One block of
    the image is in memory at a time.
    """
    ndim = len(shape)
    tables = []
    for block in iter_blocks(shape):
        label_image = read_labels(block)
        ids = positive_ids(label_image)
        if not len(ids):
            continue
        compact = relabel(label_image, ids)
        del label_image
        table = {"label": ids, "area": np.bincount(compact.ravel(), minlength=len(ids) + 1)[1:]}
        slices = ndimage.find_objects(compact)
        for axis in range(ndim):
            table[f"bbox-{axis}"] = [s[axis].start + block[axis].start for s in slices]
            table[f"bbox-{axis + ndim}"] = [s[axis].stop + block[axis].start for s in slices]
        tables.append(pd.DataFrame(table))

    columns = ["label", "area", *(f"bbox-{i}" for i in range(2 * ndim))]
    if not tables:
        return pd.DataFrame({column: np.empty(0, dtype=np.int64) for column in columns})
    how = {"area": "sum"}
    how.update({f"bbox-{axis}": "min" for axis in range(ndim)})
    how.update({f"bbox-{axis + ndim}": "max" for axis in range(ndim)})
    return pd.concat(tables).groupby("label", sort=True).agg(how).reset_index()[columns]


def group_labels(regions: pd.DataFrame, shape: tuple[int, ...], radius_factor: float):
    """Yield (sorted label ids, region) of the groups of labels to measure together.

    The region (a tuple of slices) contains the bounding box of every label of
    the group, extended by its background ring. Labels centred in the same
    block make a group; a label much larger than a block is its own group, so
    that it does not enlarge the region of others.
    """
    ndim = len(shape)
    block_shape = np.array(BLOCK_SHAPE[-ndim:])
    labels = regions["label"].to_numpy()
    bbox_min = regions[[f"bbox-{axis}" for axis in range(ndim)]].to_numpy()
    bbox_max = regions[[f"bbox-{axis + ndim}" for axis in range(ndim)]].to_numpy()
    margins = np.ceil(radius_factor * equivalent_radius(regions["area"].to_numpy(dtype=np.float64), ndim))
    margins = margins.astype(np.int64)[:, None]
    crop_min = np.maximum(bbox_min - margins, 0)
    crop_max = np.minimum(bbox_max + margins, shape)

    blocks = (bbox_min + bbox_max) // 2 // block_shape
    oversized = ((crop_max - crop_min) > 2 * block_shape).any(axis=1)
    groups = {}
    for i in range(len(labels)):
        key = ("label", i) if oversized[i] else tuple(blocks[i])
        groups.setdefault(key, []).append(i)
    for members in groups.values():
        region = tuple(
            slice(int(lo), int(hi)) for lo, hi in zip(crop_min[members].min(axis=0), crop_max[members].max(axis=0))
        )
        yield labels[members], region


def shift_coordinates(df: pd.DataFrame, offset: list[int]) -> pd.DataFrame:
    """Move the coordinate columns of a region starting at `offset` to image coordinates."""
    ndim = len(offset)
    for column in df.columns:
        if match := COORDINATE_COLUMN.match(column):
            df[column] = df[column] + offset[int(match.group(1)) % ndim]
        elif COORDINATE_LIST_COLUMN.match(column):
            df[column] = [coords + np.array(offset) for coords in df[column]]
        elif SLICE_COLUMN.match(column):
            df[column] = [
                tuple(slice(s.start + o, s.stop + o) for s, o in zip(slices, offset)) for slices in df[column]
            ]
    return df


def measure_local_background(
    label_image: np.ndarray,
    channel_images: list[np.ndarray],
    regions: pd.DataFrame,
    radius_factor: float,
    threads: int = 1,
) -> tuple[pd.DataFrame, list[pd.DataFrame]]:
    """Measure each label's local background ring in every channel.

    A label's ring is every unlabelled (label 0) pixel within `radius_factor`
    times the label's equivalent radius of the label's edge. Each label is
    measured on its own, so the rings of nearby labels can overlap and share
    pixels. Pixels of any label are never part of a ring.

    The images must contain the whole crop of every label in `regions` (see
    group_labels), as far as it lies inside the full image.

    `regions` is the structural regionprops table: its "label", "area" and
    "bbox-*" columns give each label's size and bounding box, so the label
    image is not scanned again. Labels are measured on `threads` threads
    (scipy's distance transform releases the GIL), except those with a crop of
    more than LARGE_CROP_VOXELS, which are measured one at a time.

    Returns a table of ring sizes ("label", "bg_area") and, for each channel
    in `channel_images`, a table of "label", "bg_median_intensity" and
    "bg_std_intensity" (population std, ddof=0). Labels with an empty ring
    have bg_area 0 and NaN background intensities.
    """
    ndim = label_image.ndim
    labels = regions["label"].to_numpy()
    max_distances = radius_factor * equivalent_radius(regions["area"].to_numpy(dtype=np.float64), ndim)
    bbox_min = regions[[f"bbox-{axis}" for axis in range(ndim)]].to_numpy()
    bbox_max = regions[[f"bbox-{axis + ndim}" for axis in range(ndim)]].to_numpy()

    margins = np.ceil(max_distances).astype(np.int64)[:, None]
    crop_min = np.maximum(bbox_min - margins, 0)
    crop_max = np.minimum(bbox_max + margins, label_image.shape)
    crops = [tuple(slice(int(lo), int(hi)) for lo, hi in zip(*bounds)) for bounds in zip(crop_min, crop_max)]
    crop_voxels = np.prod(crop_max - crop_min, axis=1)

    def measure_one(i: int) -> tuple[int, list[float], list[float]]:
        label, max_distance = labels[i], max_distances[i]
        crop = crops[i]
        crop_labels = label_image[crop]
        # Distance of every pixel in the crop to the nearest pixel of this label.
        distance = ndimage.distance_transform_edt(crop_labels != label)
        ring = (crop_labels == 0) & (distance <= max_distance)
        del distance
        n_pixels = int(np.count_nonzero(ring))
        if not n_pixels:
            return 0, [np.nan] * len(channel_images), [np.nan] * len(channel_images)
        medians, stds = [], []
        for channel_image in channel_images:
            # Native dtype: np.median and np.std accumulate in float64 anyway.
            values = channel_image[crop][ring]
            medians.append(float(np.median(values)))
            stds.append(float(np.std(values, dtype=np.float64)))
        return n_pixels, medians, stds

    results = [None] * len(labels)
    small = [i for i in range(len(labels)) if crop_voxels[i] <= LARGE_CROP_VOXELS]
    if threads > 1 and len(small) > 1:
        with ThreadPoolExecutor(max_workers=threads) as executor:
            for i, result in zip(small, executor.map(measure_one, small)):
                results[i] = result
    for i in range(len(labels)):
        if results[i] is None:
            results[i] = measure_one(i)

    area_df = pd.DataFrame({"label": labels, "bg_area": np.array([r[0] for r in results], dtype=np.int64)})
    channel_dfs = [
        pd.DataFrame(
            {
                "label": labels,
                "bg_median_intensity": [r[1][k] for r in results],
                "bg_std_intensity": [r[2][k] for r in results],
            }
        )
        for k in range(len(channel_images))
    ]
    return area_df, channel_dfs


def sanitize_suffix(text: str) -> str:
    return re.sub(r"[^0-9A-Za-z]+", "_", text).strip("_") or "channel"


def measure_structural_regions(label_image: np.ndarray, extra_properties: list[str]) -> pd.DataFrame:
    is_2d = label_image.ndim == 2
    base_properties = BASE_STRUCTURAL_PROPERTIES_2D if is_2d else BASE_STRUCTURAL_PROPERTIES_ND

    try:
        table = regionprops_table(label_image, properties=base_properties)
    except NotImplementedError:
        base_properties = BASE_STRUCTURAL_PROPERTIES_ND
        table = regionprops_table(label_image, properties=base_properties)

    df = pd.DataFrame(table)

    if "perimeter" in df.columns:
        with np.errstate(divide="ignore", invalid="ignore"):
            df["form_factor"] = np.where(
                df["perimeter"] > 0,
                4 * np.pi * df["area"] / np.square(df["perimeter"]),
                0.0,
            )

    if extra_properties:
        # Requested explicitly by the user: let a NotImplementedError (e.g. a
        # 2D-only property against a 3D label image) surface as a clear error
        # rather than being silently dropped like the opportunistic base set.
        extra_table = regionprops_table(label_image, properties=("label", *extra_properties))
        df = df.merge(pd.DataFrame(extra_table), on="label")

    return df


def measure_intensity(
    label_image: np.ndarray,
    intensity_image: np.ndarray,
    suffix: str,
    extra_intensity_properties: list[str],
    percentiles: list[float],
    background: pd.DataFrame | None,
) -> pd.DataFrame:
    properties = BASE_INTENSITY_PROPERTIES + tuple(extra_intensity_properties)
    extra_functions = [pixel_std_intensity]

    if percentiles:
        q = np.asarray(percentiles, dtype=float)

        def intensity_percentiles(regionmask, intensity_image):
            # One call per label computes every requested percentile at once.
            return np.percentile(intensity_image[regionmask], q)

        extra_functions.append(intensity_percentiles)

    table = regionprops_table(
        label_image,
        intensity_image=intensity_image,
        properties=properties,
        extra_properties=extra_functions,
    )
    df = pd.DataFrame(table)

    # regionprops_table expands an array-valued property into
    # "intensity_percentiles-0", "intensity_percentiles-1", ...
    df = df.rename(
        columns={
            "pixel_std_intensity": "std_intensity",
            **{
                f"intensity_percentiles-{i}": percentile_column_name(percentile)
                for i, percentile in enumerate(percentiles)
            },
        }
    )

    df["cv_intensity"] = safe_divide(df["std_intensity"], df["mean_intensity"])

    if background is not None:
        # A label with no unlabelled pixel in its ring (e.g. packed in by its
        # neighbours) has NaN background columns.
        df = df.merge(background, on="label", how="left")
        df["sbr_intensity"] = safe_divide(df["mean_intensity"], df["bg_median_intensity"])
        df["snr_intensity"] = safe_divide(df["mean_intensity"] - df["bg_median_intensity"], df["bg_std_intensity"])

    return df.rename(columns={col: f"{col}_{suffix}" for col in df.columns if col != "label"})


def read_region(level_data, fixed: dict[int, int], region: tuple[slice, ...]) -> np.ndarray:
    """Read `region` (over the axes that are not fixed) of one timepoint/channel."""
    remaining = iter(region)
    indexer = tuple(fixed[axis] if axis in fixed else next(remaining) for axis in range(level_data.ndim))
    return np.asarray(level_data[indexer])


def read_padded_region(level_data, fixed: dict[int, int], region: tuple[slice, ...]) -> np.ndarray:
    """read_region, with zeros where the region lies beyond the end of the array.

    Independently-built multiscale pyramids (e.g. ZarrSmith's own converter vs.
    ngff-zarr's to_multiscales, used by Cellpose) can round a coarse level's
    dimensions a pixel or two differently even from the same base image.
    """
    sizes = [size for axis, size in enumerate(level_data.shape) if axis not in fixed]
    inside = tuple(slice(min(s.start, size), min(s.stop, size)) for s, size in zip(region, sizes))
    if inside == tuple(region):
        return read_region(level_data, fixed, region)
    out = np.zeros(tuple(s.stop - s.start for s in region), dtype=level_data.dtype)
    if all(s.stop > s.start for s in inside):
        out[tuple(slice(0, s.stop - s.start) for s in inside)] = read_region(level_data, fixed, inside)
    return out


def measure_group(
    ids: np.ndarray,
    region: tuple[slice, ...],
    read_labels,
    read_channel,
    channel_suffixes: list[str],
    extra_properties: list[str],
    extra_intensity_properties: list[str],
    percentiles: list[float],
    background_radius: float,
    threads: int,
) -> pd.DataFrame:
    """Measure the labels `ids` (sorted), all inside `region`, in every channel.

    `read_labels(region)` and `read_channel(k, region)` read the labels and the
    k-th measured channel.
    """
    label_image = read_labels(region)
    # Only the labels of this group, numbered from 1.
    compact = relabel(label_image, ids)
    df = measure_structural_regions(compact, extra_properties)

    n_channels = len(channel_suffixes)
    backgrounds = [None] * n_channels
    channel_images = None
    if background_radius > 0:
        # Every channel of the region is held in memory so that each label's
        # background ring is computed once and measured in all channels.
        channel_images = [read_channel(k, region) for k in range(n_channels)]
        compact_label = df["label"].to_numpy()
        bg_area, backgrounds = measure_local_background(
            label_image, channel_images, df.assign(label=ids[compact_label - 1]), background_radius, threads
        )
        for table in (bg_area, *backgrounds):
            table["label"] = compact_label
        df = df.merge(bg_area, on="label", how="left")
    del label_image

    for k in range(n_channels):
        intensity_df = measure_intensity(
            compact,
            channel_images[k] if channel_images is not None else read_channel(k, region),
            channel_suffixes[k],
            extra_intensity_properties,
            percentiles,
            backgrounds[k],
        )
        df = df.merge(intensity_df, on="label")

    df["label"] = ids[df["label"].to_numpy() - 1]
    return shift_coordinates(df, [s.start for s in region])


def main():
    args = parse_args()

    channel_indices = parse_int_list(args.channels)
    extra_properties = parse_token_list(args.extra_properties)
    extra_intensity_properties = drop_already_measured(parse_token_list(args.extra_intensity_properties))
    percentiles = parse_percentile_list(args.intensity_percentiles)
    if args.background_radius < 0:
        raise ValueError(f"--background-radius must be >= 0, got {args.background_radius:g}")
    threads = args.threads if args.threads is not None else available_cpus()
    if threads < 1:
        raise ValueError(f"--threads must be >= 1, got {threads}")

    if args.storage_options:
        # ZarrSmith after 0.7.0; parse_storage_options refuses credentials
        from zarrsmith.cli.__arguments import parse_storage_options
        from zarrsmith.utils.remote import set_storage_options

        set_storage_options(parse_storage_options(args.storage_options))
    intensity_source = mm.ZarrManager(str(args.intensity))
    intensity_axes = intensity_source.metadata["axes"].lower()
    if args.intensity_resolution_level < 0 or args.intensity_resolution_level >= len(intensity_source.data):
        raise ValueError(
            f"--intensity-resolution-level {args.intensity_resolution_level} is out of "
            f"range for input with {len(intensity_source.data)} level(s)"
        )
    intensity_data = intensity_source.data[args.intensity_resolution_level]

    if "c" not in intensity_axes:
        raise ValueError(f"Intensity dataset does not contain a channel axis: axes={intensity_axes}")
    c_index = intensity_axes.index("c")
    n_channels = intensity_data.shape[c_index]

    if not channel_indices:
        channel_indices = list(range(n_channels))
    for channel_idx in channel_indices:
        if channel_idx < 0 or channel_idx >= n_channels:
            raise ValueError(f"Channel index {channel_idx} is out of range for {n_channels} channel(s)")

    channel_names = intensity_source.metadata.get("channel_names")
    channel_suffixes = {}
    for channel_idx in channel_indices:
        if channel_names and channel_idx < len(channel_names):
            channel_suffixes[channel_idx] = f"ch{channel_idx}_{sanitize_suffix(str(channel_names[channel_idx]))}"
        else:
            channel_suffixes[channel_idx] = f"ch{channel_idx}"

    labels_source = mm.ZarrManager(str(args.labels))
    labels_axes = labels_source.metadata["axes"].lower()
    if args.labels_resolution_level < 0 or args.labels_resolution_level >= len(labels_source.data):
        raise ValueError(
            f"--labels-resolution-level {args.labels_resolution_level} is out of "
            f"range for input with {len(labels_source.data)} level(s)"
        )
    labels_data = labels_source.data[args.labels_resolution_level]

    t_index_int = intensity_axes.index("t") if "t" in intensity_axes else None
    t_index_lbl = labels_axes.index("t") if "t" in labels_axes else None
    # A singleton T axis on the intensity image is dropped when labels have none.
    squeeze_int_t = (
        t_index_int is not None
        and t_index_lbl is None
        and intensity_data.shape[t_index_int] == 1
    )
    if squeeze_int_t:
        print(f"Dropping singleton T axis from intensity image (axes={intensity_axes})")
    elif (t_index_int is not None) != (t_index_lbl is not None):
        raise ValueError(
            "Intensity and labels disagree on whether a time axis is present "
            f"(intensity axes={intensity_axes}, labels axes={labels_axes})"
        )
    if (
        not squeeze_int_t
        and t_index_int is not None
        and intensity_data.shape[t_index_int] != labels_data.shape[t_index_lbl]
    ):
        raise ValueError(
            "Intensity and labels have a different number of timepoints "
            f"({intensity_data.shape[t_index_int]} vs {labels_data.shape[t_index_lbl]})"
        )

    if squeeze_int_t:
        timepoints = [None]
        int_t_fixed = {t_index_int: 0}
    else:
        timepoints = range(intensity_data.shape[t_index_int]) if t_index_int is not None else [None]
        int_t_fixed = {}

    frame_tables = []

    for t in timepoints:
        intensity_fixed = dict(int_t_fixed)
        if t is not None:
            intensity_fixed[t_index_int] = t
        labels_fixed = {t_index_lbl: t} if t_index_lbl is not None else {}

        frame_shape = tuple(
            size for axis, size in enumerate(intensity_data.shape) if axis != c_index and axis not in intensity_fixed
        )
        labels_shape = tuple(size for axis, size in enumerate(labels_data.shape) if axis not in labels_fixed)
        if len(labels_shape) != len(frame_shape):
            raise ValueError(f"Rank mismatch: labels shape {labels_shape} vs intensity shape {frame_shape}")
        if labels_shape != frame_shape:
            print(
                f"Adjusting label image shape from {labels_shape} to "
                f"{frame_shape} (pyramid rounding mismatch between "
                f"--intensity-resolution-level={args.intensity_resolution_level} and "
                f"--labels-resolution-level={args.labels_resolution_level})"
            )

        def read_labels(region):
            return read_padded_region(labels_data, labels_fixed, region)

        def read_channel(k, region):
            return read_region(intensity_data, {**intensity_fixed, c_index: channel_indices[k]}, region)

        regions = scan_labels(read_labels, frame_shape)
        groups = list(group_labels(regions, frame_shape, args.background_radius))
        print(f"Measuring {len(regions)} label(s) in {len(groups)} group(s)", flush=True)
        if not groups:
            # No labels: measure one empty pixel to get a table with the right columns.
            groups = [(np.empty(0, dtype=np.int64), (slice(0, 1),) * len(frame_shape))]

        group_tables = [
            measure_group(
                ids,
                region,
                read_labels,
                read_channel,
                [channel_suffixes[channel_idx] for channel_idx in channel_indices],
                extra_properties,
                extra_intensity_properties,
                percentiles,
                args.background_radius,
                threads,
            )
            for ids, region in groups
        ]
        df = pd.concat(group_tables, ignore_index=True).sort_values("label", ignore_index=True)

        if t is not None:
            df.insert(0, "timepoint", t)
        frame_tables.append(df)

    features = pd.concat(frame_tables, ignore_index=True) if frame_tables else pd.DataFrame()
    if args.dataset_id:
        features.insert(0, "dataset_id", args.dataset_id)

    features.to_csv(args.output, index=False)

    intensity_source.close()
    labels_source.close()

    print(f"Measured channel(s): {[(idx, channel_suffixes[idx]) for idx in channel_indices]}")
    print(f"Wrote {len(features)} row(s) across {len(timepoints)} timepoint(s) to {args.output}")


if __name__ == "__main__":
    main()
