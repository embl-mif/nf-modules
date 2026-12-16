# TAPENADE_MASK

Uses the [ZarrSmith](https://github.com/embl-mif/zarrsmith) library: its Python API (in `resources/usr/bin/tapenade_mask.py`).

Computes a foreground (tissue) mask of one channel of an OME-Zarr image with
[tapenade](https://github.com/GuignardLab/tapenade)'s `compute_mask`, and writes it as a `uint8`
label OME-Zarr (1 = mask, 0 = background). The channel is picked by name or index, and defaults
to a channel called `DAPI`.

- **Channel:** `meta.mask_channel` holds a name (the omero channel label, e.g. `DAPI`, `Alexa 488`)
  or a 0-based index. An unknown name fails with the list of channel names of the image.
- **Mask:** computed once, at `mask_resolution_level`, one timepoint at a time: blur (`sigma_blur`),
  threshold (`snp otsu`, `otsu` or a fixed `threshold`), post-processing, largest connected
  component, erosion. Pixel-based settings (`sigma_blur`, erosion steps) refer to that level.
- **Pyramid:** the other levels are that mask resized with nearest neighbour to the exact shape of
  each level of the image, so the mask lines up level for level with it (`mask_levels all`, the
  default), or from `mask_resolution_level` on (`from_level`).
- **Output:** the image's voxel sizes, units, translations, chunks and zarr format (v2 → NGFF 0.4,
  v3 → NGFF 0.5), no channel axis, marked as label data. The settings, the channel and the number
  of mask voxels are recorded in the store's attributes under `tapenade_mask`.

The output is written in full each time (an existing store is replaced; the input itself is
refused as output). The whole level is held in memory, as float32, several times over: for a
large image, compute the mask on a coarser level.

Always runs in the conda environment of `environment.yml` (tapenade 1.0.2, ZarrSmith 0.7.1 core,
Python 3.12), also when a container engine is enabled: there is no image with tapenade. Needs
`module load Miniforge3` on the cluster.

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map, see below |
| `input_zarr` | path | Input OME-Zarr image |

### `meta` keys
| Key | Script option | Description | Default |
| --- | --- | --- | --- |
| `id` | | Sample name | required |
| `zarr_output` | `--output` | Output store | `<id>_mask.ome.zarr` in the work directory |
| `mask_channel` | `--channel` | Channel to mask: name or index | `DAPI` |
| `mask_resolution_level` | `--level` | Pyramid level the mask is computed at | `0` |
| `mask_levels` | `--levels` | `all` or `from_level` | `all` |
| `mask_method` | `--method` | `snp otsu` (signal-noise product), `otsu`, or `threshold` | `snp otsu` |
| `mask_sigma_blur` | `--sigma_blur` | Gaussian blur sigma, in pixels of the level; about 1/3 of the typical object diameter | `3` |
| `mask_threshold_factor` | `--threshold_factor` | Factor on the threshold (`snp otsu`, `otsu`) | `1` |
| `mask_threshold_value` | `--threshold_value` | Fixed threshold on the blurred raw values (`threshold`) | `0.5` |
| `mask_post_processing` | `--post_processing` | `fill_holes` (3D, then each plane along every axis), `convex_hull`, or `none` | `fill_holes` |
| `mask_keep_largest_cc` | `--keep_largest_cc` | Keep only the largest connected component | `true` |
| `mask_registered_image` | `--registered_image` | `snp otsu` only: ignore zero voxels (padding) | `false` |
| `mask_n_erosion_steps` | `--n_erosion_steps` | Erosion iterations after post-processing (the image border is not eroded) | `0` |

The defaults are tapenade's, except `sigma_blur`, which tapenade requires. Extra options can be
passed with `ext.args`.

## Output
| Name | Type | Description |
| --- | --- | --- |
| `zarr` | `tuple(meta, zarr)` | Mask label OME-Zarr (`meta.zarr_output`) |
| `versions` | path | `versions.yml` |

## Example

The settings of the gastruloid pipeline (mask of DAPI on the 0.7 µm isotropic image, no hole
filling, two erosions):

```nextflow
include { TAPENADE_MASK } from '../../modules/local/tapenade_mask/main'

ch = Channel.of(
    [[id: 'series_01', zarr_output: '/scratch/series_01_mask.ome.zarr',
      mask_channel: 'DAPI', mask_sigma_blur: 3, mask_threshold_factor: 0.8,
      mask_post_processing: 'none', mask_keep_largest_cc: true, mask_n_erosion_steps: 2],
     file('/scratch/series_01_resampled.ome.zarr')]
)
TAPENADE_MASK(ch)
```

In a workflow that carries the converted image's `zarr_output` in `meta`, set `zarr_output` to
the mask path before calling the module (`meta + [zarr_output: meta.mask_output]`).
