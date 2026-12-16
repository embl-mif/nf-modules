#!/usr/bin/env python3

"""
Measure per-cell morphology and per-channel band intensities against the
regions OME-Zarr written by create_endomorph_regions.py, and summarize the
image, including its empty area.

With N ring depths (--ring-depths, only the count is used here), the regions
zarr holds bands 1..N (R1..RN, nested: RK = pixels with value 1..K), N+1 =
empty, N+2 = not imaged and N+3 = empty but touching the image border. A cell
is measured if create_endomorph_regions.py painted any band pixel for it; a
cell with no painted band pixel was excluded there for touching the image
border. Likewise only the gaps of N+1 are measured: those of N+3 are cut by the
field of view.

Writes one CSV of per-cell measurements (morphology + the mean of every
--measure-channels channel in each of R1..RN and in the whole cell), one CSV
of per-gap measurements (centroid and area of every connected empty region not
touching the border) and one CSV of per-image summary metrics (cell and gap
counts, and empty-area statistics).

Stripped down from endo_morph's features.py/run_endo_morph.py
(Z:\\people\\gritti\\projects\\Candelas_Adrian\\endo_morph).
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import zarrsmith.microscope_manager as mm
from zarrsmith.utils.options import parse_list
from zarrsmith.utils.axes import max_plane, recorded_voxel_size, spatial_units
from zarrsmith.utils.labels import fit_shape, label_plane, resolve_channel
from scipy import ndimage as ndi
from skimage.measure import regionprops


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Measure per-cell morphology and band intensities against the "
            "R1..RN bands of --regions, measure the gaps (empty regions not "
            "touching the border), and summarize the image (cell and gap counts "
            "and empty area); write all three as CSVs."
        )
    )
    parser.add_argument("--intensity", required=True, type=Path)
    parser.add_argument("--labels", required=True, type=Path)
    parser.add_argument("--regions", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--output-summary", required=True, type=Path)
    parser.add_argument("--output-gaps", required=True, type=Path,
                        help="CSV with one row per gap (empty region not touching the border).")
    parser.add_argument("--ring-depths", type=str, default="6 9 24",
                        help="The ring depths --regions was made with; only their number N "
                             "is used (bands 1..N, N+1 = empty, N+2 = not imaged, "
                             "N+3 = empty touching the border).")
    parser.add_argument("--measure-channels", type=str, default=None,
                        help="Intensity channels (index or exact name, separated by "
                             "comma/semicolon/whitespace) to average in every region. "
                             "Default: all channels.")
    parser.add_argument("--intensity-resolution-level", type=int, default=0)
    parser.add_argument("--labels-resolution-level", type=int, default=0)
    parser.add_argument("--timepoint", type=int, default=0)
    parser.add_argument("--dataset-id", type=str, default=None)
    return parser.parse_args()


# --- loading -----------------------------------------------------------------


def column_labels(channel_names: list[str], indices: list[int]) -> list[str]:
    """Channel names usable in column names; a repeated name gets its index appended."""
    labels = [channel_names[i].strip().replace(" ", "_") or f"ch{i}" for i in indices]
    return [f"{lab}_{i}" if labels.count(lab) > 1 else lab for lab, i in zip(labels, indices)]


# --- per-cell morphology + band intensities, and per-image summary --------------


def orientation_degrees(skimage_orientation: float) -> float:
    """Angle of the major axis w.r.t. the image x-axis, in (-90, 90].

    0 = horizontal, positive = counter-clockwise as the image is displayed
    (row 0 at the top). skimage reports the angle to the row axis instead.
    """
    angle = np.degrees(skimage_orientation) - 90.0
    return angle + 180.0 if angle <= -90.0 else angle


def cells_columns(n_regions: int, channel_labels: list[str]) -> list[str]:
    # Fixed so the result always has these columns, even for an image with
    # zero measured cells.
    regions = [f"R{k}" for k in range(1, n_regions + 1)] + ["cell"]
    return (
        [
            "label", "centroid_y_px", "centroid_x_px", "area_px", "area", "perimeter",
            "major_axis_length", "minor_axis_length", "aspect_ratio", "orientation_deg",
        ]
        + [f"R{k}_area_px" for k in range(1, n_regions + 1)]
        + [f"{region}_{label}_mean" for region in regions for label in channel_labels]
    )


def measure_cells(
    labels: np.ndarray, regions: np.ndarray, image: np.ndarray, n_regions: int,
    channels: list[int], channel_labels: list[str], pixel_size_yx: tuple[float, float],
) -> pd.DataFrame:
    """One row per cell that create_endomorph_regions.py painted a band pixel for (a
    cell with no painted band pixel was excluded there for touching the image border):
    morphology, plus the mean of each channel in `channels` in each band R1..RN
    (nested, from `regions`) and over the whole cell mask."""
    py, px = pixel_size_yx
    pixel_area = py * px
    rows = []

    for prop in regionprops(labels):
        r0, c0, r1, c1 = prop.bbox
        cell_mask = labels[r0:r1, c0:c1] == prop.label
        region_crop = regions[r0:r1, c0:c1]
        in_band = (region_crop >= 1) & (region_crop <= n_regions)
        if not (cell_mask & in_band).any():
            continue  # excluded for touching the image border: no band was painted

        crop = image[:, r0:r1, c0:c1]
        masks = {f"R{k}": cell_mask & in_band & (region_crop <= k) for k in range(1, n_regions + 1)}
        masks["cell"] = cell_mask

        minor = prop.axis_minor_length
        row = {
            "label": prop.label,
            "centroid_y_px": prop.centroid[0],
            "centroid_x_px": prop.centroid[1],
            "area_px": int(prop.area),
            "area": prop.area * pixel_area,
            # Perimeter/axes are in pixels; convert assuming isotropic XY sampling.
            "perimeter": prop.perimeter * px,
            "major_axis_length": prop.axis_major_length * px,
            "minor_axis_length": minor * px,
            "aspect_ratio": prop.axis_major_length / minor if minor > 0 else np.nan,
            "orientation_deg": orientation_degrees(prop.orientation),
        }
        for k in range(1, n_regions + 1):
            row[f"R{k}_area_px"] = int(masks[f"R{k}"].sum())

        for region, region_mask in masks.items():
            n = int(region_mask.sum())
            for channel, label in zip(channels, channel_labels):
                values = crop[channel][region_mask]
                row[f"{region}_{label}_mean"] = float(values.mean()) if n else np.nan

        rows.append(row)

    return pd.DataFrame(rows, columns=cells_columns(n_regions, channel_labels))


GAPS_COLUMNS = ["gap_id", "centroid_y_px", "centroid_x_px", "area_px", "area"]


def measure_gaps(regions: np.ndarray, n_regions: int, pixel_size_yx: tuple[float, float]) -> pd.DataFrame:
    """One row per gap: connected region of label N+1 of `regions` (the gaps touching the image
    border are N+3 and are not measured). Same connectivity as create_endomorph_regions.py."""
    pixel_area = pixel_size_yx[0] * pixel_size_yx[1]
    gaps, _ = ndi.label(regions == n_regions + 1)
    rows = [
        {
            "gap_id": prop.label,
            "centroid_y_px": prop.centroid[0],
            "centroid_x_px": prop.centroid[1],
            "area_px": int(prop.area),
            "area": prop.area * pixel_area,
        }
        for prop in regionprops(gaps)
    ]
    return pd.DataFrame(rows, columns=GAPS_COLUMNS)


def summarize_image(labels: np.ndarray, regions: np.ndarray, n_regions: int, n_cells_analysed: int,
                    n_gaps_analysed: int, pixel_size_yx: tuple[float, float]) -> dict:
    """Cell and gap counts and areas. Empty = label N+1, not imaged = N+2 and empty touching the
    border = N+3 of `regions`; percentages are of the imaged area. `empty_*` counts only the gaps
    not touching the border; the border gaps are still cell-free, so they never count as
    undetected cells."""
    pixel_area = pixel_size_yx[0] * pixel_size_yx[1]
    empty = regions == n_regions + 1
    border_empty = regions == n_regions + 3
    imaged = regions != n_regions + 2
    labelled = labels > 0
    n_imaged = int(imaged.sum())
    n_empty = int(empty.sum())
    n_border_empty = int(border_empty.sum())
    unlabelled = int((~labelled & imaged).sum())
    empty_in_cells = int((empty & labelled).sum())
    any_empty_unlabelled = int(((empty | border_empty) & ~labelled).sum())
    pct = (lambda n: 100.0 * n / n_imaged) if n_imaged else (lambda n: np.nan)
    return {
        "n_cells": len(np.unique(labels[labelled])),
        "n_cells_analysed": n_cells_analysed,
        "n_gaps": n_gaps_analysed + int(ndi.label(border_empty)[1]),
        "n_gaps_analysed": n_gaps_analysed,
        "image_area": labels.size * pixel_area,
        "imaged_area": n_imaged * pixel_area,
        "empty_area": n_empty * pixel_area,
        "empty_area_pct": pct(n_empty),
        "empty_border_area": n_border_empty * pixel_area,
        "empty_border_area_pct": pct(n_border_empty),
        "unlabelled_area_pct": pct(unlabelled),
        "undetected_cell_area_pct": pct(unlabelled - any_empty_unlabelled),
        "empty_in_cells_area_pct": pct(empty_in_cells),
    }


def main():
    args = parse_args()
    n_regions = len(parse_list(args.ring_depths))
    if n_regions < 1:
        raise ValueError("--ring-depths needs at least one value")

    intensity_source = mm.ZarrManager(str(args.intensity))
    intensity_md = intensity_source.metadata
    intensity_axes = intensity_md["axes"].lower()
    if args.intensity_resolution_level < 0 or args.intensity_resolution_level >= len(intensity_source.data):
        raise ValueError(
            f"--intensity-resolution-level {args.intensity_resolution_level} is out of "
            f"range for input with {len(intensity_source.data)} level(s)"
        )
    image = max_plane(
        intensity_source.data[args.intensity_resolution_level], intensity_axes, args.timepoint)
    voxel = recorded_voxel_size(intensity_md, args.intensity_resolution_level)  # None for an axis the file did not record: pixels
    pixel_size_yx, unit = (voxel["y"] or 1.0, voxel["x"] or 1.0), spatial_units(intensity_md).get("x")
    channel_names = list(intensity_md.get("channel_names") or [f"Channel {i}" for i in range(image.shape[0])])

    labels_source = mm.ZarrManager(str(args.labels))
    labels_md = labels_source.metadata
    if args.labels_resolution_level < 0 or args.labels_resolution_level >= len(labels_source.data):
        raise ValueError(
            f"--labels-resolution-level {args.labels_resolution_level} is out of "
            f"range for input with {len(labels_source.data)} level(s)"
        )
    voxel = recorded_voxel_size(labels_md, args.labels_resolution_level)  # None for an axis the file did not record: pixels
    labels_pixel_size_yx, _ = (voxel["y"] or 1.0, voxel["x"] or 1.0), spatial_units(labels_md).get("x")
    if not np.allclose(pixel_size_yx, labels_pixel_size_yx):
        print(f"WARNING: pixel size differs between --intensity {pixel_size_yx} and "
              f"--labels {labels_pixel_size_yx}; using --intensity's")
    if abs(pixel_size_yx[0] - pixel_size_yx[1]) > 1e-6 * pixel_size_yx[1]:
        print(f"WARNING: anisotropic XY pixels {pixel_size_yx}: perimeter/axis lengths use the X size")

    labels = label_plane(labels_source, args.labels_resolution_level, args.timepoint, name="--labels")
    if not np.issubdtype(labels.dtype, np.integer):
        labels = labels.astype(np.int64)
    if labels.shape != image.shape[1:]:
        print(f"Adjusting labels shape from {labels.shape} to {image.shape[1:]} (pyramid rounding mismatch)")
        labels = fit_shape(labels, image.shape[1:])

    regions_source = mm.ZarrManager(str(args.regions))
    regions = label_plane(regions_source, 0, 0, name="--regions")
    if regions.shape != image.shape[1:]:
        print(f"Adjusting regions shape from {regions.shape} to {image.shape[1:]} (pyramid rounding mismatch)")
        regions = fit_shape(regions, image.shape[1:])
    if regions.max() > n_regions + 3:
        raise ValueError(
            f"--regions has label {int(regions.max())} but --ring-depths gives {n_regions} band(s) "
            f"(labels up to {n_regions + 3}): pass the ring depths the regions were made with"
        )

    specs = parse_list(args.measure_channels)
    channels = [resolve_channel(spec, channel_names, len(channel_names)) for spec in specs] if specs else list(range(image.shape[0]))
    channel_labels = column_labels(channel_names, channels)
    print(f"Measured channels: {dict(zip(channel_labels, channels))}")

    cells = measure_cells(labels, regions, image, n_regions, channels, channel_labels, pixel_size_yx)
    if args.dataset_id:
        cells.insert(0, "dataset_id", args.dataset_id)
    cells.to_csv(args.output, index=False)

    gaps = measure_gaps(regions, n_regions, pixel_size_yx)
    if args.dataset_id:
        gaps.insert(0, "dataset_id", args.dataset_id)
    gaps.to_csv(args.output_gaps, index=False)

    summary = summarize_image(labels, regions, n_regions, len(cells), len(gaps), pixel_size_yx)
    for col in ("area", "aspect_ratio", "perimeter"):
        summary[f"mean_{col}"] = cells[col].mean() if col in cells.columns and len(cells) else np.nan

    py, px = pixel_size_yx
    summary = {
        **({"dataset_id": args.dataset_id} if args.dataset_id else {}),
        **summary,
        "pixel_size_y": py,
        "pixel_size_x": px,
        "unit": unit,
        "n_regions": n_regions,
        "measured_channels": json.dumps(dict(zip(channel_labels, channels))),
    }
    pd.DataFrame([summary]).to_csv(args.output_summary, index=False)

    intensity_source.close()
    labels_source.close()
    regions_source.close()

    print(f"Empty area: {summary['empty_area_pct']:.2f}% of the imaged area")
    print(f"Wrote {len(cells)} cell row(s) to {args.output}")
    print(f"Wrote {len(gaps)} gap row(s) to {args.output_gaps} "
          f"(excluded {summary['n_gaps'] - len(gaps)} touching the border)")
    print(f"Wrote image summary to {args.output_summary}")


if __name__ == "__main__":
    main()
