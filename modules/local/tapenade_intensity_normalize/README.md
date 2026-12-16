# TAPENADE_INTENSITY_NORMALIZE

Uses the [ZarrSmith](https://github.com/embl-mif/zarrsmith) library: its Python API (in `resources/usr/bin/tapenade_intensity_normalize.py`).

Corrects the intensity loss with depth of the channels of an OME-Zarr image against a reference
channel (default `DAPI`), with [tapenade](https://github.com/GuignardLab/tapenade)'s
`normalize_intensity`, and writes the corrected channels as a `float32` OME-Zarr, **NaN outside
the mask**.

For each corrected channel, tapenade:

1. raises the reference to a power that depends on the channel's excitation wavelength
   (405: 1.0, 488: 0.82, 555: 0.51, 647: 0.47; a channel without a wavelength: 1.0);
2. smooths it with a Gaussian of `sigma` voxels, averaged over the labelled voxels inside the
   mask (the cells, when labels are given; the whole mask otherwise);
3. divides the channel by it;
4. rescales the result so that its median over the planes around the brightest plane of the
   normalised reference matches the median of the raw channel around the brightest plane of the
   reference (`z - width` .. `z + width - 1`).

The reference channel itself is corrected too by default, as a check: it should come out flat
along z.

- **Channels:** `normalize_reference_channel` and `normalize_channels` take names (the omero
  channel labels) or 0-based indices. Channels are written in the order given, with their names.
- **Wavelengths:** `normalize_wavelengths` gives one value per channel of the image, in order
  (`647;555;488;405`), or `channel=wavelength` pairs (`C1=647;C2=555;C3=488;DAPI=405`). Only 405,
  488, 555 and 647 have a coefficient; `none` means no power. Without wavelengths every channel
  is divided by the plain reference (a warning is printed).
- **Mask and labels:** label images of the same image (non-zero = in), e.g. from `TAPENADE_MASK`
  and the merged Cellpose labels. The level of the same shape as the corrected level is used,
  else the finest level resized with nearest neighbour.
- **Smoothed channels:** `normalize_smooth_channels` (e.g. `C1`) also writes those corrected
  channels smoothed, as extra channels named `<channel>_blurred` after the corrected ones: a
  Gaussian of `normalize_smooth_sigma` voxels (default 1) averaged over the valid (masked) voxels
  only, NaN outside the mask. `normalize_smooth_sigma` is one value for all the smoothed channels,
  or one per channel, in the order of `normalize_smooth_channels` (`C1;C2` with `1;2`); any other
  number of values is an error. The gastruloid analysis measures C1 this way: measure the image with
  `FEATURE_EXTRACTION` (every channel by default) and classify on `C1_blurred`.
- **NaN outside the mask:** kept on purpose. Measuring the corrected image with
  `FEATURE_EXTRACTION` (`regionprops` means) then gives NaN for a cell that reaches
  outside the mask, which the downstream classification drops, as the original analysis did.
- **Level and pyramid:** computed once, at `normalize_resolution_level`, one timepoint at a time;
  `sigma` is in voxels of that level. The other pyramid levels are the corrected channels resized
  linearly (anti-aliased where they shrink) over valid voxels only, NaN outside the mask of that
  level.
- **Output:** the image's voxel sizes, units, translations, chunks and zarr format (v2 → NGFF 0.4,
  v3 → NGFF 0.5). The settings (channels, wavelengths, sigma, width, mask and labels) are
  recorded in the store's attributes under `tapenade_intensity_normalize`.

The image must be 3D (spatial axes `zyx`, with or without `t` and `c`). The output is written in
full each time (an existing store is replaced; the inputs themselves are refused as output).
`sigma` is given explicitly: tapenade 1.0.2's automatic choice of sigma fails as released.

Memory: every corrected channel is held in memory as float32, next to tapenade's full-size
temporaries (label `process_high`). For a large image, correct a coarser level.

Always runs in the conda environment of `environment.yml`, the same file as the other tapenade
modules (tapenade 1.0.2, ZarrSmith 0.7.1 core, Python 3.12), so they all use one environment.
Needs `module load Miniforge3` on the cluster.

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map, see below |
| `input_zarr` | path | Input OME-Zarr image (the raw channels, e.g. the resampled image) |
| `mask_zarr` | path | Mask label OME-Zarr of the same image (staged in `mask/`) |
| `labels_zarr` | path | Cell label OME-Zarr of the same image (staged in `labels/`), or `assets/NO_LABELS_ZARR` |

### `meta` keys
| Key | Script option | Description | Default |
| --- | --- | --- | --- |
| `id` | | Sample name | required |
| `zarr_output` | `--output` | Output store | `<id>_normalized.ome.zarr` in the work directory |
| `normalize_reference_channel` | `--reference_channel` | Reference channel: name or index | `DAPI` |
| `normalize_channels` | `--channels` | Channels to correct and write, separated by `;` or `,` | every channel |
| `normalize_wavelengths` | `--wavelengths` | Wavelength per channel, or `channel=wavelength` pairs | none |
| `normalize_resolution_level` | `--level` | Pyramid level the correction is computed at | `0` |
| `normalize_sigma` | `--sigma` | Sigma of the smoothing of the reference, in voxels of the level | `20` |
| `normalize_width` | `--width` | Planes around the brightest plane used to rescale | `3` |
| `normalize_smooth_channels` | `--smooth_channels` | Corrected channels also written smoothed, separated by `;` or `,` | none |
| `normalize_smooth_sigma` | `--smooth_sigma` | Sigma of the masked Gaussian, in voxels of the level: one for all the smoothed channels, or one per channel in the same order, separated by `;` or `,` | `1` |
| `normalize_smooth_suffix` | `--smooth_suffix` | Suffix of the smoothed channels' names | `_blurred` |

Extra options can be passed with `ext.args`.

## Output
| Name | Type | Description |
| --- | --- | --- |
| `zarr` | `tuple(meta, zarr)` | Corrected float32 OME-Zarr, NaN outside the mask (`meta.zarr_output`) |
| `versions` | path | `versions.yml` |

## Example

The gastruloid pipeline (LSM980, C1 647, C2 555, C3 488, DAPI 405 as reference), on the 0.7 µm
isotropic image, with the `TAPENADE_MASK` mask and the merged Cellpose labels, plus C1 smoothed
with sigma 1 as `C1_blurred` (output channels `C1, C2, C3, DAPI, C1_blurred`):

```nextflow
include { TAPENADE_INTENSITY_NORMALIZE } from '../../modules/local/tapenade_intensity_normalize/main'

normalize_in = ch_images
    .map { meta, image -> tuple(meta.id, meta, image) }
    .join(TAPENADE_MASK.out.zarr.map { meta, mask -> tuple(meta.id, mask) })
    .join(CELLPOSE_SAM_SEGMENTATION.out.labels.map { meta, labels -> tuple(meta.id, labels) })
    .map { _id, meta, image, mask, labels ->
        tuple(meta + [zarr_output: meta.normalized_output,
                      normalize_wavelengths: '647;555;488;405', normalize_sigma: 20,
                      normalize_smooth_channels: 'C1', normalize_smooth_sigma: 1],
              image, mask, labels)
    }
TAPENADE_INTENSITY_NORMALIZE(normalize_in)
```

Without labels, pass `file("${projectDir}/../../assets/NO_LABELS_ZARR")` in their place.
