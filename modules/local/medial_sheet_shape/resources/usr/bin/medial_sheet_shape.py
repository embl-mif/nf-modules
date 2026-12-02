#!/usr/bin/env python3

"""
Shape of a curved, sheet-like tissue mask (an OME-Zarr label image, non-zero = tissue), one row
of measurements per timepoint (port of the gastruloid analysis' shape_analysis_medial_sheet.py).

For the mask at --level, with the voxel size of that level (from the NGFF metadata):

  1. optionally smooth the mask (Gaussian of --smooth_sigma voxels, then > --smooth_threshold);
  2. PCA of the foreground voxel positions (in physical units): PC1, PC2, PC3;
  3. fit a quadratic medial surface PC3 = f(PC1, PC2) by least squares;
  4. measure the projected and the bending-corrected (curved) area of the medial sheet;
  5. measure the curved PC1 and PC2 axis lengths;
  6. measure the tissue height along PC3 where the two longest axis paths cross;
  7. compute bending ratios, aspect ratios, the tissue volume and the equivalent flat-sheet
     thickness (volume / curved area).

A timepoint whose analysis fails gets a row with status `failed` and the error, instead of
failing the task. Lengths are in the units of the image (usually micrometer): the `_um` column
names of the original analysis are kept.

The PCA and the quadratic fit are computed with numpy, as scikit-learn computes them (PCA from
the covariance matrix with the sign convention of sklearn's svd_flip; least squares with an
intercept), so the results match the original script up to floating-point precision.
"""

import argparse
import sys
import traceback
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage
from scipy.ndimage import gaussian_filter


def str2bool(value):
    text = str(value).strip().lower()
    if text in ("true", "1", "yes", "y"):
        return True
    if text in ("false", "0", "no", "n"):
        return False
    raise argparse.ArgumentTypeError(f"Expected true or false, got {value!r}.")


def parse_args():
    parser = argparse.ArgumentParser(description="Medial-sheet shape measurements of a tissue mask OME-Zarr.")
    parser.add_argument("--mask", required=True, type=Path, help="Mask OME-Zarr (non-zero = tissue).")
    parser.add_argument("--id", required=True, help="Sample name (first column).")
    parser.add_argument("--output", required=True, type=Path, help="Output CSV.")
    parser.add_argument("--level", type=int, default=0, help="Pyramid level of the mask. Default: 0.")
    parser.add_argument("--smooth", type=str2bool, default=True, help="Smooth the mask. Default: true.")
    parser.add_argument("--smooth_sigma", type=float, default=8.0,
                        help="Gaussian sigma of the smoothing, in voxels of --level. Default: 8.")
    parser.add_argument("--smooth_threshold", type=float, default=0.4,
                        help="Threshold of the smoothed mask. Default: 0.4.")
    parser.add_argument("--medial_half_thickness", type=float, default=1.4,
                        help="Half-thickness of the band around the fitted surface that gives the "
                             "footprint of the medial sheet, in physical units. Default: 1.4.")
    parser.add_argument("--grid_resolution", type=float, default=0.7,
                        help="Resolution of the PC1-PC2 measurement grid, in physical units. Default: 0.7.")
    parser.add_argument("--pc3_line_step", type=float, default=0.7,
                        help="Sampling step of the tissue height along PC3, in physical units. Default: 0.7.")
    parser.add_argument("--footprint_closing_size", type=int, default=3,
                        help="Size of the binary closing of the rasterised footprint (1: none). Default: 3.")
    parser.add_argument("--fill_footprint_holes", type=str2bool, default=True,
                        help="Fill the holes of the footprint. Default: true.")
    return parser.parse_args()


# ---------------------------------------------------------------------------
# scikit-learn equivalents
# ---------------------------------------------------------------------------

def pca_fit_transform(coords):
    """PCA of centred ``coords`` (N x 3): (scores N x 3, components 3 x 3), components sorted by
    decreasing variance, each signed so that its largest absolute entry is positive (sklearn)."""
    covariance = coords.T @ coords / max(len(coords) - 1, 1)
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    components = eigenvectors[:, np.argsort(eigenvalues)[::-1]].T
    rows = np.arange(components.shape[0])
    components *= np.sign(components[rows, np.argmax(np.abs(components), axis=1)])[:, None]
    return coords @ components.T, components


def quadratic_features(u, v):
    """sklearn's PolynomialFeatures(degree=2, include_bias=False) of two inputs: u, v, u², uv, v²."""
    return np.column_stack((u, v, u * u, u * v, v * v))


def least_squares(features, target):
    """LinearRegression: (intercept, coefficients, R²)."""
    design = np.column_stack((np.ones(len(features)), features))
    solution, *_ = np.linalg.lstsq(design, target, rcond=None)
    fitted = design @ solution
    ss_res = float(np.sum((target - fitted) ** 2))
    ss_tot = float(np.sum((target - target.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return float(solution[0]), solution[1:], r2


# ---------------------------------------------------------------------------
# Analysis (shape_analysis_medial_sheet.analyze_sample, on an array)
# ---------------------------------------------------------------------------

def analyze(mask_original, voxel_size, args):
    if mask_original.ndim != 3:
        raise ValueError(f"Expected a 3D mask with shape (Z, Y, X), but found shape {mask_original.shape}.")
    if np.count_nonzero(mask_original) == 0:
        raise ValueError("The original mask contains no foreground voxels.")

    if args.smooth:
        mask_processed = gaussian_filter(mask_original.astype(np.float32), sigma=args.smooth_sigma) > args.smooth_threshold
    else:
        mask_processed = mask_original.copy()
    processed_voxel_count = int(np.count_nonzero(mask_processed))
    if processed_voxel_count == 0:
        raise ValueError("The processed mask contains no foreground voxels. Check smooth_sigma and smooth_threshold.")

    # Foreground coordinates in physical units, PCA
    coords_um = np.column_stack(np.nonzero(mask_processed)).astype(float) * voxel_size
    centre_um = coords_um.mean(axis=0)
    coords_pca, components = pca_fit_transform(coords_um - centre_um)
    del coords_um
    pc1, pc2, pc3 = coords_pca[:, 0], coords_pca[:, 1], coords_pca[:, 2]

    # Quadratic medial surface PC3 = f(PC1, PC2)
    intercept, coefficients, surface_fit_r2 = least_squares(quadratic_features(pc1, pc2), pc3)
    predict = lambda u, v: intercept + quadratic_features(u, v) @ coefficients
    pc3_fitted = predict(pc1, pc2)

    # Thin medial band
    medial_selection = np.abs(pc3 - pc3_fitted) <= args.medial_half_thickness
    if np.count_nonzero(medial_selection) == 0:
        raise ValueError("No voxels were selected for the medial band. Increase medial_half_thickness.")
    pc1_medial, pc2_medial = pc1[medial_selection], pc2[medial_selection]

    # PC1-PC2 measurement grid
    res = args.grid_resolution
    pc1_min = np.floor(pc1_medial.min() / res) * res
    pc1_max = np.ceil(pc1_medial.max() / res) * res
    pc2_min = np.floor(pc2_medial.min() / res) * res
    pc2_max = np.ceil(pc2_medial.max() / res) * res
    pc1_axis = np.arange(pc1_min, pc1_max + res, res)
    pc2_axis = np.arange(pc2_min, pc2_max + res, res)
    PC1_grid, PC2_grid = np.meshgrid(pc1_axis, pc2_axis)

    # Rasterised medial-band footprint
    u = np.rint((pc1_medial - pc1_min) / res).astype(int)
    v = np.rint((pc2_medial - pc2_min) / res).astype(int)
    footprint = np.zeros(PC1_grid.shape, dtype=bool)
    footprint[v, u] = True
    if args.footprint_closing_size > 1:
        footprint = ndimage.binary_closing(
            footprint, structure=np.ones((args.footprint_closing_size,) * 2, dtype=bool))
    if args.fill_footprint_holes:
        footprint = ndimage.binary_fill_holes(footprint)
    footprint_pixel_count = int(np.count_nonzero(footprint))
    if footprint_pixel_count == 0:
        raise ValueError("The PC1-PC2 footprint is empty after rasterization.")

    # Projected area
    grid_pixel_area = res ** 2
    projected_area = footprint_pixel_count * grid_pixel_area

    # Fitted surface on the grid and its gradient
    PC3_grid = predict(PC1_grid.ravel(), PC2_grid.ravel()).reshape(PC1_grid.shape)
    c_pc1, c_pc2, c_pc1_sq, c_pc1_pc2, c_pc2_sq = coefficients
    gradient_pc1 = c_pc1 + 2 * c_pc1_sq * PC1_grid + c_pc1_pc2 * PC2_grid
    gradient_pc2 = c_pc2 + c_pc1_pc2 * PC1_grid + 2 * c_pc2_sq * PC2_grid

    # Curved (bending-corrected) area
    local_area_factor = np.sqrt(1 + gradient_pc1 ** 2 + gradient_pc2 ** 2)
    curved_surface_area = float(np.sum(local_area_factor[footprint] * grid_pixel_area))
    if curved_surface_area <= 0:
        raise ValueError("Calculated curved surface area is zero.")

    # Curved PC1 and PC2 axis lengths
    segment_pc1 = np.sqrt(res ** 2 + np.diff(PC3_grid, axis=1) ** 2)
    valid_pc1 = footprint[:, :-1] & footprint[:, 1:]
    pc1_lengths = np.sum(segment_pc1 * valid_pc1, axis=1)
    pc1_axis_length = float(np.max(pc1_lengths))
    pc1_row = int(np.argmax(pc1_lengths))

    segment_pc2 = np.sqrt(res ** 2 + np.diff(PC3_grid, axis=0) ** 2)
    valid_pc2 = footprint[:-1, :] & footprint[1:, :]
    pc2_lengths = np.sum(segment_pc2 * valid_pc2, axis=0)
    pc2_axis_length = float(np.max(pc2_lengths))
    pc2_column = int(np.argmax(pc2_lengths))
    if pc1_axis_length <= 0 or pc2_axis_length <= 0:
        raise ValueError("At least one axis length is zero. Check the grid resolution and footprint.")

    projected_pc1_length = float(np.sum(valid_pc1[pc1_row]) * res)
    projected_pc2_length = float(np.sum(valid_pc2[:, pc2_column]) * res)

    # PC3 tissue height where the two paths cross
    intersection_pc1 = float(PC1_grid[pc1_row, pc2_column])
    intersection_pc2 = float(PC2_grid[pc1_row, pc2_column])
    intersection_pc3 = float(PC3_grid[pc1_row, pc2_column])
    intersection_inside = bool(footprint[pc1_row, pc2_column])

    margin = 2 * float(np.max(voxel_size))
    step = args.pc3_line_step
    line_values = np.arange(float(pc3.min() - margin), float(pc3.max() + margin) + step, step)
    line_pca = np.column_stack((np.full_like(line_values, intersection_pc1),
                                np.full_like(line_values, intersection_pc2), line_values))
    line_voxels = (line_pca @ components + centre_um) / voxel_size
    sampled = ndimage.map_coordinates(mask_processed.astype(np.uint8),
                                      [line_voxels[:, 0], line_voxels[:, 1], line_voxels[:, 2]],
                                      order=0, mode="constant", cval=0).astype(bool)
    transitions = np.diff(np.pad(sampled.astype(np.int8), 1, mode="constant", constant_values=0))
    starts = np.flatnonzero(transitions == 1)
    ends = np.flatnonzero(transitions == -1) - 1
    if len(starts) == 0:
        pc3_height = np.nan
    else:
        distances = []
        for start, end in zip(starts, ends):
            lower, upper = line_values[start], line_values[end]
            distances.append(0.0 if lower <= intersection_pc3 <= upper
                             else min(abs(intersection_pc3 - lower), abs(intersection_pc3 - upper)))
        chosen = int(np.argmin(distances))
        pc3_height = float((line_values[ends[chosen]] + step / 2) - (line_values[starts[chosen]] - step / 2))

    tissue_volume = processed_voxel_count * float(np.prod(voxel_size))
    flat_thickness = tissue_volume / curved_surface_area
    finite_height = np.isfinite(pc3_height) and pc3_height > 0
    ratio = lambda a, b, ok=True: a / b if ok and b > 0 else np.nan

    return {
        "projected_area_um2": projected_area,
        "curved_surface_area_um2": curved_surface_area,
        "bending_area_ratio": curved_surface_area / projected_area,
        "curved_pc1_length_um": pc1_axis_length,
        "curved_pc2_length_um": pc2_axis_length,
        "pc3_height_at_intersection_um": pc3_height,
        "projected_pc1_length_um": projected_pc1_length,
        "projected_pc2_length_um": projected_pc2_length,
        "equivalent_flat_sheet_thickness_um": flat_thickness,
        "pc1_bending_ratio": ratio(pc1_axis_length, projected_pc1_length),
        "pc2_bending_ratio": ratio(pc2_axis_length, projected_pc2_length),
        "pc1_pc2_aspect_ratio": ratio(pc1_axis_length, pc2_axis_length),
        "pc1_pc3_aspect_ratio": ratio(pc1_axis_length, pc3_height, finite_height),
        "pc2_pc3_aspect_ratio": ratio(pc2_axis_length, pc3_height, finite_height),
        "pc3_local_flat_thickness_ratio": ratio(pc3_height, flat_thickness, bool(np.isfinite(pc3_height))),
        "tissue_volume_um3": tissue_volume,
        "surface_fit_r2": surface_fit_r2,
        "axis_intersection_inside_footprint": intersection_inside,
    }


def main():
    import zarrsmith.microscope_manager as mm
    from zarrsmith.utils.axes import metadata_axes

    args = parse_args()
    mask = mm.ZarrManager(str(args.mask), mode="r")
    axes = metadata_axes(mask.metadata)
    if "c" in axes:
        sys.exit(f"medial_sheet_shape: error: the mask has a channel axis (axes {axes}).")
    if axes.replace("t", "") != "zyx":
        sys.exit(f"medial_sheet_shape: error: the mask must be 3D (zyx), got axes {axes}.")
    if not 0 <= args.level < len(mask.data):
        sys.exit(f"medial_sheet_shape: error: level {args.level} is out of range ({len(mask.data)} level(s)).")
    voxel_size = np.array(mask.metadata["scales"][args.level], dtype=float)  # z, y, x
    units = list(mask.metadata.get("units") or [])
    print(f"{args.id}: level {args.level}, voxel size (z, y, x) {voxel_size.tolist()} {units}", flush=True)

    data = mask.data[args.level]
    timepoints = range(int(data.shape[0])) if "t" in axes else [None]
    rows = []
    for t in timepoints:
        row = {"dataset_id": args.id}
        if t is not None:
            row["timepoint"] = t
        try:
            frame = np.asarray(data[t] if t is not None else data) != 0
            row.update({"status": "success", **analyze(frame, voxel_size, args)})
            print(f"  timepoint {t}: curved area {row['curved_surface_area_um2']:.2f}, bending ratio "
                  f"{row['bending_area_ratio']:.3f}, R² {row['surface_fit_r2']:.4f}", flush=True)
        except Exception as error:  # one failed timepoint is reported, not fatal (as the original batch)
            row.update({"status": "failed", "error_message": f"{type(error).__name__}: {error}"})
            print(f"  timepoint {t}: FAILED: {row['error_message']}", flush=True)
            traceback.print_exc()
        row.update({"level": args.level, "voxel_size_zyx": ";".join(f"{v:g}" for v in voxel_size),
                    "unit": units[-1] if units else ""})
        rows.append(row)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.output, index=False)
    print(f"Wrote {args.output} (zarrsmith {version('zarrsmith')})")


if __name__ == "__main__":
    main()
