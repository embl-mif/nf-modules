# MIP

Uses the [ZarrSmith](https://github.com/embl-mif/zarrsmith) library: its command line (`zarrsmith project`).

Creates a multiscale OME-Zarr holding the maximum-intensity projection over Z of the input, at every resolution level, with `zarrsmith project`. Z is removed from the voxel sizes, units and translations (y/x translations are kept).

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map (`id`, `zarr_output`; `input_uri`: a remote image to read in place instead of `input_zarr`, with `params.storage_options`) |
| `input_zarr` | path | Input OME-Zarr with a Z axis, or a `NO_*` sentinel with `meta.input_uri` |

## Output
| Name | Type | Description |
| --- | --- | --- |
| `zarr` | `tuple(meta, zarr)` | MIP OME-Zarr (`meta.zarr_output`) |
| `versions` | path | `versions.yml` |
