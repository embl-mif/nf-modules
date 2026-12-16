# CHECK_INPUT

Uses the [ZarrSmith](https://github.com/embl-mif/zarrsmith) library: its command line (`zarrsmith check`) and its Python API (in `resources/usr/bin/check_ome_zarr_input.py`).

Decides whether an OME-Zarr input can be used as it is, or must be converted first. Used by
[PREPARE_IMAGES](../../../subworkflows/local/prepare_images/README.md) for OME-Zarr inputs that ask
for no conversion.

It runs `zarrsmith check`, which reads the metadata only, never the pixels, with the ZarrSmith
reader every later step uses (`ZarrManager`), so it takes a few seconds whatever the image's size.
Its exit status is the verdict: 0 `use`, 3 `convert`, 4 refuse (the task fails with its reasons).

`zarrsmith check` is not in a ZarrSmith release yet (branch `check_ome_zarr`). With a ZarrSmith that
lacks it (the 0.7.1 images), the module runs the same check from its own script,
`resources/usr/bin/check_ome_zarr_input.py` (on the task's `PATH` through `moduleBinaries`).
Remove the script and the fallback once the modules pin a release with `zarrsmith check`.

| Finding | Result |
| --- | --- |
| An OME-Zarr image ZarrSmith reads | `use` |
| Not a Zarr store, no OME-NGFF multiscales metadata, or metadata ZarrSmith cannot read | `convert`, with the reason |
| An OME-Zarr plate, well or bioformats2raw root | error, naming a field image to give instead |
| A label image | error |
| `meta.check_levels` has a level the image does not have | error |
| `meta.check_channels` has a channel index the image does not have, or a name | error (the channel columns take indices) |
| y/x chunks larger than the tiles (or than 2048 voxels without tile sizes) | `use`, with a warning |

A `convert` verdict is an error when no copy will be made: for a remote store (read in place) and
for `meta.convert == 'never'`. The task then fails with the reason.

## Input

| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map, see below |
| `local_image` | path | The OME-Zarr (or a `NO_*` sentinel when given by URI) |
| `image_uri` | val | URI of the OME-Zarr (`https://`, `s3://`, `gs://`, read with `params.storage_options`), or empty |

### `meta` keys

| Key | Description |
| --- | --- |
| `id` | Dataset id, for the messages |
| `source` | Where the image really is, for the messages (a staged input is a link in the work dir) |
| `convert` | The row's `convert` mode: `never` makes a `convert` verdict an error |
| `check_levels` | Resolution levels the later steps read |
| `check_channels` | The row's channel columns (indices, `;`, `,` or space-separated) |
| `check_tile_size_y`, `check_tile_size_x` | Tile sizes in voxels, for the chunk warning. Optional |

## Output

| Name | Type | Description |
| --- | --- | --- |
| `verdict` | `tuple(meta, VERDICT, REASON)` | `use` or `convert`, and why it must be converted (empty for `use`) |
| `report` | `tuple(meta, path)` | `<id>_input_check.json`: verdict, reasons, warnings, and the image's NGFF version, axes, levels, shape, chunks, data type and channel names |

## Software

ZarrSmith (the release of the other ZarrSmith modules), in the image `params.zarrsmith_container` or
the conda environment in `environment.yml`, the same file as the other ZarrSmith modules.
