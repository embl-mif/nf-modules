# TAPENADE_LOCAL_CONTRAST

Uses the [ZarrSmith](https://github.com/embl-mif/zarrsmith) library: its Python API (in `resources/usr/bin/tapenade_local_contrast.py`).

Enhances the local contrast of one channel of an OME-Zarr image inside a mask, with
[tapenade](https://github.com/GuignardLab/tapenade)'s `local_contrast_enhancement`, and writes a
copy of the image with the enhanced channel appended, named `<channel>_enhanced` (default
`DAPI_enhanced`) with the channel's colour. The other channels are copied unchanged, so a
segmentation step can read the enhanced channel by name and later steps the raw ones, from one
store (as `CLEAN_CHANNEL` does for its `_clean` channel).

- **Channel:** `meta.contrast_channel` holds a name (the omero channel label) or a 0-based index;
  default `DAPI`. An unknown name fails with the list of channel names of the image.
- **Enhancement:** in boxes of `2 * box_size + 1` voxels, the percentiles `perc_low` and
  `perc_high` of the masked voxels are mapped to 0 and 1 (interpolated linearly between boxes,
  clipped to [0, 1]); voxels outside the mask are 0. Computed once, at
  `contrast_resolution_level`, one timepoint at a time; `box_size` is in pixels of that level.
- **Mask:** a label image of the same image (non-zero = mask), e.g. from `TAPENADE_MASK`. The
  mask level with the shape of the enhanced level is used, or else its finest level resized with
  nearest neighbour.
- **Pyramid:** the other levels of the new channel are the enhanced image resized linearly to the
  exact shape of each level of the image, anti-aliased where it shrinks.
- **Data type:** an OME-Zarr image has one data type for all its channels, so the enhanced [0, 1]
  values are stored in the image's type: scaled to its full range for an integer type (0..65535
  for `uint16`), as they are for a float type. Segmentation (Cellpose normalises each image by
  its percentiles) does not depend on this scaling.
- **Output:** the image's voxel sizes, units, translations, chunks and zarr format (v2 → NGFF 0.4,
  v3 → NGFF 0.5). A channel without a name is named `channel_<index>`, so the new one can always
  be picked by name. The settings are recorded in the store's attributes under
  `tapenade_local_contrast`.

The output is written in full each time (an existing store is replaced; the inputs themselves are
refused as output). The enhanced level is held in memory as float64, several times over: for a
large image, enhance a coarser level.

Always runs in the conda environment of `environment.yml`, the same file as `TAPENADE_MASK`'s
(tapenade 1.0.2, ZarrSmith 0.7.1 core, Python 3.12), so both use one environment. Needs
`module load Miniforge3` on the cluster.

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map, see below |
| `input_zarr` | path | Input OME-Zarr image |
| `mask_zarr` | path | Mask label OME-Zarr of the same image (staged in `mask/`) |

### `meta` keys
| Key | Script option | Description | Default |
| --- | --- | --- | --- |
| `id` | | Sample name | required |
| `zarr_output` | `--output` | Output store | `<id>_enhanced.ome.zarr` in the work directory |
| `contrast_channel` | `--channel` | Channel to enhance: name or index | `DAPI` |
| `contrast_resolution_level` | `--level` | Pyramid level the enhancement is computed at | `0` |
| `contrast_box_size` | `--box_size` | Half-size of the boxes, in pixels of the level | `10` |
| `contrast_perc_low` | `--perc_low` | Percentile (0-100) mapped to 0 | `1` |
| `contrast_perc_high` | `--perc_high` | Percentile (0-100) mapped to 1 | `99` |
| `contrast_suffix` | `--suffix` | Suffix of the new channel's name | `_enhanced` |

Extra options can be passed with `ext.args`.

## Output
| Name | Type | Description |
| --- | --- | --- |
| `zarr` | `tuple(meta, zarr)` | OME-Zarr with every input channel plus the enhanced one (`meta.zarr_output`) |
| `versions` | path | `versions.yml` |

## Example

The gastruloid pipeline: DAPI of the 0.7 µm isotropic image, inside the `TAPENADE_MASK` mask,
then Cellpose on `DAPI_enhanced`:

```nextflow
include { TAPENADE_MASK           } from '../../modules/local/tapenade_mask/main'
include { TAPENADE_LOCAL_CONTRAST } from '../../modules/local/tapenade_local_contrast/main'

TAPENADE_MASK(ch_images.map { meta, zarr -> tuple(meta + [zarr_output: meta.mask_output], zarr) })

// Join on meta.id: TAPENADE_MASK's meta carries the mask's zarr_output.
contrast_in = ch_images
    .map { meta, image -> tuple(meta.id, meta, image) }
    .join(TAPENADE_MASK.out.zarr.map { meta, mask -> tuple(meta.id, mask) })
    .map { _id, meta, image, mask -> tuple(meta + [zarr_output: meta.enhanced_output], image, mask) }
TAPENADE_LOCAL_CONTRAST(contrast_in)
```
