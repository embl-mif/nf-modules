# ZARRSMITH_FUSE_LABELS

Merges the label tiles of one tiled segmentation (CELLPOSE_SAM_ZARR_MIF, one store per tile) into one OME-Zarr label image, with `zarrsmith fuse-labels --tiles_csv ... --label_offset_step ... --label_mapping ...` (no blending, label data). It replaces PREALLOCATE_ZARR, WRITE_RELABELED_TILE and POPULATE_PYRAMID in the tiled Cellpose subworkflow.

- **Placement:** each tile sits at the NGFF translation of its own store, so no tile bounds are needed.
- **Numbering:** labels are numbered as LOCAL_LABEL_MATCHER numbered the graph nodes (every non-zero id + `tile_index * label_offset_step`, from the tiles CSV; zarrsmith first checks that the staged stores and the CSV list the same tiles, and writes the offsets it used to `<output name>.label_offsets.csv` next to the output), then LABEL_SOLVER's global mapping (`--label_mapping`) merges the objects split between tiles.
- **No blending:** every voxel is copied from one tile, and an overlap is cut in its middle. Pyramid levels sample voxels instead of averaging them, so ids are never mixed.
- **Pyramid:** follows the source image from `resolution_level` on (`--infer_downscale_factors <source> --start_level <resolution_level>`; `num_levels`/`downscale_factor` override it), so level k of the labels matches level `resolution_level + k` of the image.
- **Layout:** chunks, shards and the number of fusion workers follow `zarrsmith fuse`'s defaults (about 4 MB chunks, 256 MB shards, workers cut to what fits in memory, at most `task.cpus`).

- **Time-lapses:** each tile store may hold a batch of timepoints along `t` (`t_min` in the tiles CSV), with one mapping per timepoint (`-lm T=JSON`), so objects are merged within each timepoint only.
- **Parallel jobs** (`meta.fuse_step`): `allocate` creates the output with every level, empty (`--allocate_only`); then `write` jobs fuse level 0 of their timepoints (`-tp`, `meta.timepoints`) and share of the regions (`--write_regions K/N`, `meta.write_regions`), each with the mappings of its timepoints only; then `ZARRSMITH_FUSE_LABELS_PYRAMID` builds the other levels. zarrsmith records every finished job next to the output (`<name>.write_regions/`) and the pyramid refuses, listing them, while one is missing. Every step must get the same tiles and options, and an absolute `zarr_output` every job sees. Without `fuse_step`, one job fuses everything.

The output is written in full by a single job or by `allocate` (an existing store and its job records are replaced). zarrsmith also writes `<output>.transforms.json` (the position of every tile) next to the output.

Requires a ZarrSmith release after 0.7.0 (time-lapses, `--allocate_only`, `--write_regions`, remote inputs).

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map, see below |
| `tile_labels` | path | Label stores of every tile (and batch of timepoints), staged in `tiles/` |
| `tile_rows` | val | `[tile_index, store name, t_min]` of every staged store (`t_min` null without a `t` axis), written to the tiles CSV |
| `global_mappings` | path | LABEL_SOLVER's mapping (JSON); for a time-lapse one per timepoint, `<id>_t<T>_global_label_mapping.json`; a `NO_*` sentinel for `allocate` |
| `local_image` | path | Source image (or a `NO_*` sentinel when given by URI), for the pyramid levels |
| `image_uri` | val | Source image URI, or empty |

### `meta` keys
| Key | Required | Description |
| --- | --- | --- |
| `id` | yes | Source image name |
| `label_offset_step` | yes | Same value as LOCAL_LABEL_MATCHER |
| `zarr_output` | no | Output path. Default: `<id>_merged_labels.ome.zarr` in the work directory. Required, absolute, with `fuse_step` |
| `timelapse` | no | `true` when the stores have a `t` axis (tiles CSV with `t_min`, one mapping per timepoint) |
| `fuse_step` | no | `allocate` or `write`; unset: one job fuses everything |
| `timepoints` | no | `write`: the timepoints to fuse (a list). Default: every timepoint |
| `write_regions` | no | `write`: the share of the regions, `K/N`. Default: every region |
| `resolution_level` | no | Source level that was segmented. Default: 0 |
| `num_levels` | no | Pyramid levels. Default: as the source from `resolution_level` on |
| `downscale_factor` | no | Factor between levels, one value or `z y x`. Default: as the source |
| `dtype` | no | Output dtype. Default: `uint32` |
| `pyramid_method` | no | `nearest` or `mode` for the pyramid levels. Default: `nearest` (zarrsmith's default for labels) |

Extra options of `zarrsmith fuse-labels` (e.g. `-cs`, `-ms`, `--shards`, `-cp`) can be passed with `ext.args`.

## Output
| Name | Type | Description |
| --- | --- | --- |
| `zarr` | tuple(val(meta), path) | Merged OME-Zarr label image (for `allocate` and `write`: the output being written) |

`ZARRSMITH_FUSE_LABELS_PYRAMID` takes `tuple(val(meta), val(writes))`, emitted once every write job of the output is done, and runs `zarrsmith pyramid` on `meta.zarr_output`; its `zarr` output is the finished label image.
| `versions` | path | `versions.yml` |
