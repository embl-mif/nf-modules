# ZARRSMITH_PYRAMID

Rebuilds every pyramid level after level 0 of an OME-Zarr image, in place, with `zarrsmith pyramid`, one task per output shard (chunk on zarr v2). The levels and factors are the ones the store was laid out with (e.g. by ZARRSMITH_ALLOCATE from the source image). Used after a writer that fills only level 0.

Runs in `ghcr.io/embl-mif/zarrsmith:0.7.1` when a container engine is enabled (Apptainer on the EMBL cluster; the image is set in `conf/modules.config`), otherwise in the conda environment of `environment.yml` (ZarrSmith 0.7.1, the core).

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map (`id`) |
| `output_zarr` | path | The OME-Zarr image to update |
| `method` | val | `mean` (images, probabilities), `nearest` or `mode` (labels); empty: `mean` for images, `nearest` for labels |

## Output
| Name | Type | Description |
| --- | --- | --- |
| `zarr` | `tuple(meta, zarr)` | The same OME-Zarr, with its pyramid |
| `versions` | path | `versions.yml` |
