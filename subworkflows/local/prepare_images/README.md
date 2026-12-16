# PREPARE_IMAGES

The images of an input CSV (one dataset per row), ready for a workflow's later steps. Used by
`organoid_cyte` and `resample_organoid_cyte`.

Every row gets an `id`: its `dataset_id`, else `<input name>_<row number>`. Then its image is either
**used as it is** or **converted** by `CONVERSION`, by the row's `convert` column (else
`--convert`, else `auto`). Nothing is ever written into an input.

| Input | `convert` = `auto` (default) | `always` | `never` |
| --- | --- | --- | --- |
| A microscope file (not an OME-Zarr) | converted | converted | error |
| A local OME-Zarr, no conversion column that changes the data | checked: used as it is, or converted if ZarrSmith cannot read it | converted | checked: used as it is, else error |
| A local OME-Zarr, with such a column (e.g. `chunk_size`) | converted | converted | checked, the columns ignored (with a warning) |
| A remote OME-Zarr (`https://`, `s3://`, `gs://`) | checked: read in place, else error | error | checked: read in place, else error |

- **The check** (`CHECK_INPUT`) reads the metadata only, with the ZarrSmith reader every
  later step uses, in a few seconds. It stops the run, saying what to change, when no conversion
  would help: a plate, well or bioformats2raw root instead of an image (it names a field image to
  give instead), a label image, or a resolution level (`resolution_level`,
  `intensity_resolution_level`) or channel index (`cellpose_channels`, `channels`) that the image
  does not have. It warns when the image's y/x chunks are larger than the tiles, which is slower to
  read; set `chunk_size` to convert it with smaller chunks.
- **Conversion columns that change the data:** `scene_index`, `channel_names`, `channel_colors`,
  `chunk_size`, `max_size(MB)`, `zarr_format`, `num_levels`, `downscale_factor`, `subset`, `shards`,
  `shard_target_mb`, `shard_exclude_axes`, and `drop_singleton` when `true`. A row (or run, with
  `--<column>`) that sets one asks for a changed copy. `microscope` and `num_workers` do not change
  the data. A remote OME-Zarr is never converted: these columns are then ignored, with a warning.
- **A conversion** writes to the row's `output` column (default `<id>.ome.zarr`), with the row's
  conversion columns (`microscope`, `num_workers` and the ones above), each falling back to the
  run's `--<column>`, then to ZarrSmith's default.

The run log says, for every row, `used as it is` or `converted (<why>)`.

## Inputs

| Name | Type | Description |
| --- | --- | --- |
| `ch_input_csv` | channel of a path | The input CSV, with an `input` column |

## Outputs

| Name | Type | Description |
| --- | --- | --- |
| `images` | `tuple(id, image)` | The image as it is or converted (a path), or the remote address (a String). Pass it to a module with `Utils.splitImageInput` |
| `rows` | `tuple(id, row)` | Every CSV row with its `id` (and its `convert` mode), to join with the outputs of later steps |
| `checks` | `tuple(id, report)` | For every checked input, a JSON report: verdict, reasons, warnings, and the image's NGFF version, axes, levels, shape, chunks, data type and channel names |
| `versions` | path | `versions.yml` of the conversions |

A row's settings in the workflow: `Utils.setting(row, key, params)` (and `intSetting`,
`floatSetting`, `boolSetting`): the CSV cell, else `--<key>`, else null.
