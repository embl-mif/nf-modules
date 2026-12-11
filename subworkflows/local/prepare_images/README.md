# PREPARE_IMAGES

The images of an input CSV (one dataset per row), ready for a workflow's later steps. Used by
`organoid_cyte` and `resample_organoid_cyte`.

- Every row gets an `id`: its `dataset_id`, else `<input name>_<row number>`.
- An `input` at `https://`, `s3://` or `gs://` must be an OME-Zarr. It is not converted or staged:
  it goes on as its address, and every later step reads it in place.
- Any other `input` (a microscope file, or a local OME-Zarr) is converted by `ZARRSMITH_CONVERSION`
  to its `output` column (default `<id>.ome.zarr`). The conversion columns of a row (`microscope`,
  `scene_index`, `channel_names`, `channel_colors`, `chunk_size`, `max_size(MB)`, `zarr_format`,
  `num_levels`, `downscale_factor`, `subset`, `shards`, `shard_target_mb`, `shard_exclude_axes`,
  `num_workers`, `drop_singleton`) fall back to the run's `--<column>`, then to ZarrSmith's default.

## Inputs

| Name | Type | Description |
| --- | --- | --- |
| `ch_input_csv` | channel of a path | The input CSV, with an `input` column |

## Outputs

| Name | Type | Description |
| --- | --- | --- |
| `images` | `tuple(id, image)` | The converted image (a path), or the remote address (a String). Pass it to a module with `Utils.splitImageInput` |
| `rows` | `tuple(id, row)` | Every CSV row with its `id`, to join with the outputs of later steps |
| `versions` | path | `versions.yml` of the conversions |

A row's settings in the workflow: `Utils.setting(row, key, params)` (and `intSetting`,
`floatSetting`, `boolSetting`): the CSV cell, else `--<key>`, else null.
