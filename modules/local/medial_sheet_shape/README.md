# MEDIAL_SHEET_SHAPE

Uses the [ZarrSmith](https://github.com/embl-mif/zarrsmith) library: its Python API (in `resources/usr/bin/medial_sheet_shape.py`).

Measures the shape of a curved, sheet-like tissue mask (a label OME-Zarr, non-zero = tissue, e.g.
from `TAPENADE_MASK`) and writes one CSV row per timepoint. A port of the gastruloid analysis'
`shape_analysis_medial_sheet.py`, reading the mask from OME-Zarr and the voxel size from its NGFF
metadata instead of `mask.tif` and a hard-coded voxel size.

For the mask at `medial_resolution_level`:

1. smooth it (Gaussian of `medial_smooth_sigma` voxels, then `> medial_smooth_threshold`);
2. PCA of the foreground voxel positions, in physical units: PC1, PC2, PC3;
3. fit a quadratic medial surface PC3 = f(PC1, PC2) by least squares;
4. keep the voxels within `medial_half_thickness` of the surface: their footprint on a PC1-PC2
   grid (`medial_grid_resolution`), closed and hole-filled, is the medial sheet;
5. measure its projected area and its curved (bending-corrected) area;
6. measure the curved PC1 and PC2 axis lengths (the longest grid row and column) and the projected
   lengths of the same paths;
7. measure the tissue height along PC3 where these two paths cross;
8. compute the bending ratios, aspect ratios, tissue volume and equivalent flat-sheet thickness
   (volume / curved area).

## Columns

`dataset_id`, `timepoint` (only for masks with a time axis), `status` (`success` or `failed`, with
`error_message`), `projected_area_um2`, `curved_surface_area_um2`, `bending_area_ratio`,
`curved_pc1_length_um`, `curved_pc2_length_um`, `pc3_height_at_intersection_um`,
`projected_pc1_length_um`, `projected_pc2_length_um`, `equivalent_flat_sheet_thickness_um`,
`pc1_bending_ratio`, `pc2_bending_ratio`, `pc1_pc2_aspect_ratio`, `pc1_pc3_aspect_ratio`,
`pc2_pc3_aspect_ratio`, `pc3_local_flat_thickness_ratio`, `tissue_volume_um3`, `surface_fit_r2`,
`axis_intersection_inside_footprint`, then `level`, `voxel_size_zyx` and `unit`.

The column names of the original analysis are kept: lengths, areas and volumes are in the unit of
the image (`unit`, usually micrometer). A timepoint whose analysis fails (e.g. an empty mask) gets
a `failed` row instead of failing the task, as the original batch did.

The PCA and the quadratic fit are computed with numpy the way scikit-learn computes them (PCA from
the covariance matrix with sklearn's sign convention, least squares with an intercept), so the
module runs in the ZarrSmith image; results match the original script up to floating-point
precision.

## Notes

- `medial_smooth_sigma` is in voxels of the level used: 8 voxels at 0.7 µm is 5.6 µm. On a coarser
  level, scale it down (4 at level 1 of a 2x pyramid) to keep the same smoothing. The other
  distances are in physical units and do not depend on the level.
- The foreground voxel positions are held in memory (three float64 values per voxel, several
  copies): for a large mask, use a coarser level.

Runs in `ghcr.io/embl-mif/zarrsmith:0.7.1` when a container engine is enabled (Apptainer on the
EMBL cluster; the image is set in `conf/modules.config`), otherwise in the conda environment of
`environment.yml` (ZarrSmith 0.7.1, the core), the same file as the other ZarrSmith modules.

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map, see below |
| `mask_zarr` | path | Tissue mask label OME-Zarr (3D, non-zero = tissue) |

### `meta` keys
| Key | Script option | Description | Default |
| --- | --- | --- | --- |
| `id` | `--id` | Sample name | required |
| `csv_output` | `--output` | Output CSV | `<id>_medial_sheet.csv` in the work directory |
| `medial_resolution_level` | `--level` | Pyramid level of the mask | `0` |
| `medial_smooth` | `--smooth` | Smooth the mask | `true` |
| `medial_smooth_sigma` | `--smooth_sigma` | Gaussian sigma, in voxels of the level | `8` |
| `medial_smooth_threshold` | `--smooth_threshold` | Threshold of the smoothed mask | `0.4` |
| `medial_half_thickness` | `--medial_half_thickness` | Half-thickness of the medial band, physical units | `1.4` |
| `medial_grid_resolution` | `--grid_resolution` | PC1-PC2 grid resolution, physical units | `0.7` |
| `medial_pc3_line_step` | `--pc3_line_step` | Sampling step along PC3, physical units | `0.7` |
| `medial_footprint_closing_size` | `--footprint_closing_size` | Binary closing of the footprint (1: none) | `3` |
| `medial_fill_footprint_holes` | `--fill_footprint_holes` | Fill the holes of the footprint | `true` |

The defaults are the settings of the original analysis. Extra options can be passed with
`ext.args`.

## Output
| Name | Type | Description |
| --- | --- | --- |
| `csv` | `tuple(meta, csv)` | Measurements, one row per timepoint (`meta.csv_output`) |
| `versions` | path | `versions.yml` |

## Example

```nextflow
include { MEDIAL_SHEET_SHAPE } from '../../modules/local/medial_sheet_shape/main'

MEDIAL_SHEET_SHAPE(
    TAPENADE_MASK.out.zarr.map { meta, mask -> tuple(meta + [csv_output: meta.medial_sheet_output], mask) }
)
```
