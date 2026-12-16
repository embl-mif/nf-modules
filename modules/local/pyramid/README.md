# PYRAMID

Uses the [ZarrSmith](https://github.com/embl-mif/zarrsmith) library: its command line (`zarrsmith pyramid`).

Rebuilds every pyramid level after level 0 of an OME-Zarr image, in place, with `zarrsmith pyramid`, one task per output shard (chunk on zarr v2). The levels and factors are the ones the store was laid out with (e.g. by ALLOCATE from the source image). Used after a writer that fills only level 0.

Runs in `ghcr.io/embl-mif/zarrsmith:0.7.1` when a container engine is enabled (Apptainer on the EMBL cluster; the image is set in `conf/modules.config`), otherwise in the conda environment of `environment.yml` (ZarrSmith 0.7.1, the core).

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map (`id`; `zarr_output`: the image's own path, used instead of the staged `output_zarr` when it is absolute) |
| `output_zarr` | path | The OME-Zarr image to update, as staged by Nextflow |
| `method` | val | `mean` (images, probabilities), `nearest` or `mode` (labels); empty: `mean` for images, `nearest` for labels |

## Output
| Name | Type | Description |
| --- | --- | --- |
| `zarr` | `tuple(meta, zarr)` | The same OME-Zarr, with its pyramid |
| `versions` | path | `versions.yml` |

When parallel jobs wrote level 0 with `zarrsmith fuse-labels --write_regions`, ZarrSmith keeps a record of
each job next to the image (`<name>.write_regions/`) and `zarrsmith pyramid` refuses, listing the missing
timepoints or shares, until every job is recorded. It finds the records only next to the image's own path,
so give that path as an absolute `meta.zarr_output`. Used by the ilastik, Ultrack and tiled Cellpose
subworkflows, after their parallel writes (see "Writing one OME-Zarr from parallel jobs" in the
repository README).
