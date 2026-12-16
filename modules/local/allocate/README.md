# ALLOCATE

Uses the [ZarrSmith](https://github.com/embl-mif/zarrsmith) library: its command line (`zarrsmith allocate`) and its Python API (in `resources/usr/bin/write_block_args`).

Creates an empty OME-Zarr image with the geometry of a template image, with `zarrsmith allocate`: its axes, voxel size, units, origin, chunks, pyramid levels and zarr format, unless `meta` changes them. Writers then fill level 0 (e.g. ILASTIK_ZARR, RUN_ULTRACK), and PYRAMID builds the other levels. A crop moves the origin, so the output keeps its place in the template's space. An existing output with OME metadata is kept, so a rerun fills the same store again.

Runs in `ghcr.io/embl-mif/zarrsmith:0.7.1` when a container engine is enabled (Apptainer on the EMBL cluster; the image is set in `conf/modules.config`), otherwise in the conda environment of `environment.yml` (ZarrSmith 0.7.1, the core).

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map (settings below) |
| `local_template` | path | Template OME-Zarr image, or a `NO_*` sentinel when `template_uri` is given |
| `template_uri` | val | Template given as a path string (not staged), or empty |

## Settings (`meta`)
| Key | `zarrsmith allocate` option | Description | Default |
| --- | --- | --- | --- |
| `zarr_output` | `-z` | Output store | `<id>.ome.zarr` |
| `dtype` | `-dt` | Data type, e.g. `float32`, `int32` | the template's |
| `data_type` | `-dty` | `intensity` or `label`; a label output drops the channel axis unless channels are given | the template's |
| `channel_labels` (or `channel_names`) | `-cn` | Channel names: a list, or comma separated | the template's channels |
| `num_channels` | `-nc` | Number of channels, when no names are given | the template's |
| `t_min`, `t_max`, `z_min` ... `x_max` | `-cr` | Part of the template to keep (half-open, voxels of its level 0) | the whole template |
| `num_levels` | `-nl` | Pyramid levels | the template's |
| `zarr_format` | `-zf` | 2 (NGFF 0.4) or 3 (NGFF 0.5) | the template's |
| `write_block` | `-cs` (and `-sh` on zarr v3) | `{z: .., y: .., x: ..}`, the stride of a tile plan (tile size - overlap): chunks (and shards) of one stride along those axes, so that each tile's core is whole blocks and parallel tasks never write the same file; 1 along t, every channel along c, the whole axis along the others | the template's chunks and shards |

## Output
| Name | Type | Description |
| --- | --- | --- |
| `zarr` | `tuple(meta, zarr)` | The empty OME-Zarr |
| `versions` | path | `versions.yml` |
