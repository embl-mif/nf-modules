# ZARRSMITH_FUSE

Fuses the raw tiles of one mosaic into one OME-Zarr image with `zarrsmith fuse`. The mosaic can be a raw Luxendo acquisition (the folder containing `raw/`), an Opera Harmony export (the folder containing `Images/`), a Zeiss `.czi` or a folder of OME-Zarr stores placed at their NGFF translation. The output is a 3D volume, or a 2D projection with `projection` set to `max` or `sum`.

`meta` holds one row of a `zarrsmith fuse --batch` CSV, with the same column names, so a CSV written by the napari "Mosaic Fusion" widget ("Append to batch CSV") can be used as it is. Each row gives one task.

- **Fields:** each task fuses one field (a group of touching tiles). By default that is the first field, `field0`; set `fields` (e.g. `A3_field1` on an Opera plate) or `tiles` to choose another one. ZarrSmith refuses to fuse tiles from separate fields together.
- **Blending:** `blend` defaults to `sigmoid` for images. Label tiles are never blended (`none`). Tiles that a tiled segmentation numbered one by one are fused with ZARRSMITH_FUSE_LABELS instead.
- **Tile positions:** ZarrSmith writes the position of every tile to `<output name>.transforms.json` next to the output, before it fuses. This file is the `transforms` output. You can edit it and pass it back with the `transforms` column.
- **Axes:** singleton t/c/z axes are kept unless `drop_singleton` is `true`, as in ZARRSMITH_CONVERSION, because the downstream modules expect the full axis layout.
- **Fusion workers:** at most `task.cpus` (ZarrSmith lowers this to what fits in memory). Set `read_workers` to choose another number.

**Existing output:** always replaced (`--overwrite`), as in ZARRSMITH_FUSE_LABELS, so a retry after a failed attempt replaces the partial store it left. The `overwrite` column is ignored. zarrsmith only ever replaces a Zarr store: any other non-empty folder at `zarr_output` makes the task fail.

Needs the microscope readers (`zarrsmith[readers]`), which the published ZarrSmith image does not have, so this module always uses its conda environment, even under a container engine. The environment file is the same as ZARRSMITH_CONVERSION's, so Nextflow builds one environment for both. `transforms`, when given, is read where it is and is not staged.

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | One `zarrsmith fuse --batch` row, plus `id` and `zarr_output` |
| `input_dataset` | path | The mosaic: acquisition folder, Harmony export, `.czi` file or folder of OME-Zarr stores |

### `meta` keys
| Key | Required | Description |
| --- | --- | --- |
| `id` | yes | Mosaic name |
| `zarr_output` | no | Output path. Default: `<id>.ome.zarr` in the work directory |
| `microscope` | no | `luxendo`, `opera`, `zeiss` or `zarr`. Default: detected from the input |
| `scene_index`, `flatfield` | no | Zeiss scene; Opera flat-field correction (`false` to skip it) |
| `channels`, `groups`, `cameras`, `fields`, `tiles`, `skip_tiles` | no | What to fuse: space-separated names, with a name that contains spaces in double quotes (`"Alexa 488" Brightfield`) |
| `timepoints`, `reference_timepoint`, `subset` | no | Timepoints to fuse, the one that sets the geometry (or `all`), and a crop/channel selection (`z=0:100;c=DAPI`) |
| `downsample` | no | Block-mean downsampling while reading: one value or `z y x`. Default: 1 |
| `projection`, `blend`, `sigmoid_steepness`, `midline_axis` | no | How the tiles are fused (see `zarrsmith fuse --help-all`) |
| `out_dtype`, `data_type` | no | Output dtype; `intensity` or `label` |
| `transforms`, `register_cameras`, `register_model`, `register_channel` | no | Tile positions from a transforms JSON; MuVi SPIM camera registration |
| `num_levels`, `downscale_factor`, `method` | no | Pyramid |
| `zarr_format`, `chunk_size`, `max_size(MB)`, `shards`, `shard_target_mb`, `shard_exclude_axes`, `compressor`, `compressor_level`, `drop_singleton` | no | Storage layout, as in ZARRSMITH_CONVERSION |
| `channel_names`, `channel_colors` | no | Channel metadata |
| `num_workers`, `read_workers` | no | Write threads; fusion workers (default: `task.cpus`) |

An empty cell, `-1`, `none`, `null` or `nan` leaves an option unset. The exceptions are `projection`, `blend`, `shards`, `shard_exclude_axes` and `compressor`, where `none` is a value. The columns `transforms_only`, `label_offsets` and `label_mapping` are refused. Other options of `zarrsmith fuse`, such as `--infer_downscale_factors` or `--memory_fraction`, can be passed with `ext.args`. Parallel fusion over several jobs (`--allocate_only`, `--write_regions`) is not supported by this module.

## Output
| Name | Type | Description |
| --- | --- | --- |
| `zarr` | tuple(val(meta), path) | Fused OME-Zarr image |
| `transforms` | tuple(val(meta), path) | `<output name>.transforms.json`: the position of every tile |
| `versions` | path | `versions.yml` |
