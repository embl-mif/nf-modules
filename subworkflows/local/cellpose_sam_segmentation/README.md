# CELLPOSE_SAM_SEGMENTATION

Segments an OME-Zarr image with Cellpose-SAM and writes one label image (OME-Zarr) whose
pyramid follows the image. Without tile sizes, an image that fits the tile budget
(`max_tile_voxels`) is segmented whole, as one tile: with one timeframe batch, that is two jobs
(`TILE_CONSTRUCTOR`, then `CELLPOSE_SAM` writing the label image with its pyramid), and nothing
is matched or fused; its ids are Cellpose's own. Larger images, or images given tile
sizes, are cut into tiles, and the tiles are merged into the one label image. The image may be local or remote
(`https://`, `s3://`, `gs://`, read in place). Time-lapses are segmented, matched and
fused in timeframe batches (`timepoints_per_job` consecutive timeframes), and objects are
merged across tile borders within each timeframe. Used by
[conv_cellpose](../../../workflows/conv_cellpose/README.md),
[organoid_cyte](../../../workflows/organoid_cyte/README.md),
[gastruloid_sc](../../../workflows/gastruloid_sc/README.md), `kv_segmentation`, and (twice)
[CELLPOSE_SAM_TWO_PASS](../cellpose_sam_two_pass/README.md).

![CELLPOSE_SAM_SEGMENTATION, per image: TILE_CONSTRUCTOR plans the tiles of the OME-Zarr image (zarrsmith plan-tiles, tiles sized to GPU memory) and counts its timeframes. CELLPOSE_SAM runs one GPU job per tile and timeframe batch, each writing one tile label image (an OME-Zarr). LOCAL_LABEL_MATCHER compares the overlap of each tile with its neighbours, one graph per timeframe, and LABEL_SOLVER solves each timeframe into an id mapping. FUSE_LABELS_ALLOCATE creates the empty label image from the tile positions; FUSE_LABELS_WRITE jobs, one per timeframe batch and share, write level 0 of their timeframes into that same label image; PYRAMID then builds its coarser levels. An image of one tile and one timeframe batch skips these steps: its CELLPOSE_SAM job writes the label image itself, with its pyramid (dashed arrow). The subworkflow emits the label image and versions.](workflow.png)

Small cubes are tile label images (one OME-Zarr each), large cubes whole images. Stacked
boxes are steps that run as many parallel jobs. Each step waits only for its own part:
matching for every tile of a timeframe batch, solving for every graph of a timeframe, the
allocation for every tile of the image, a write job for the allocated label image and the
id mappings of its timeframe batch, and the pyramid for every write job.

## Steps

| Process | Runs | Does |
| --- | --- | --- |
| `TILE_CONSTRUCTOR` | once per image | `zarrsmith plan-tiles`: tiles sized to the GPU memory budget (`max_tile_voxels`, halo included; `tile_resize`), overlap, halo, optional ROI and each tile's right, bottom and behind neighbours. Also reads the number of timeframes. |
| `CELLPOSE_SAM` | per tile × timeframe batch | Reads the tile with its halo and the segmented channels, one timeframe at a time, and writes each timeframe to its tile label image as soon as it is segmented (ZarrSmith). |
| `LOCAL_LABEL_MATCHER` | per tile × timeframe batch | Offsets the ids of the tile and its neighbours by `tile_index × label_offset_step` and compares their overlap: one graph per timeframe. |
| `LABEL_SOLVER` | per timeframe | Multicut of the graphs of every tile (`multicut_beta`): the id mapping of the timeframe (offset id → merged id). |
| `FUSE_LABELS_ALLOCATE` | once per image | `zarrsmith fuse-labels --allocate_only`: the empty `uint32` label image with every level, from the positions of the tile label images. |
| `FUSE_LABELS_WRITE` | per timeframe batch × share | `zarrsmith fuse-labels --write_regions`: the tile labels with their offsets and the id mappings of the batch, written to level 0 of its timeframes in the one label image. Jobs never write the same file. |
| `PYRAMID` | once per image | `zarrsmith pyramid`: the coarser levels, in place, once ZarrSmith has a record of every write job. |

An image without a `t` axis, or with one timeframe, is a single timeframe batch. An image of
one tile and one timeframe batch skips every step after `CELLPOSE_SAM`: Cellpose writes
`labels_output` itself, with its pyramid.

## Take

| Name | Type | Description |
| --- | --- | --- |
| `ch_images` | `tuple(meta, image)` | The image: a local OME-Zarr (path) or a remote one (`https://`, `s3://`, `gs://`, as a string, never staged). `meta` holds the settings below. |
| `val_label_offset_step` | val | Label-id offset between tiles; larger than the labels of one tile. |
| `val_multicut_beta` | val | `LABEL_SOLVER` edge-cut trade-off. |

### `meta` keys

| Key | Default | Description |
| --- | --- | --- |
| `id` | required | Image name, used in task names and default outputs. |
| `labels_output` | `<outdir>/masks/<id>_merged_labels.ome.zarr` | Path of the label image: absolute, on a filesystem every job sees. |
| `tile_size_x`, `tile_size_y`, `tile_size_z`, `tile_overlap`, `halo`, `resolution_level`, `use_physical_units`, `x_min` … `z_max` | see `TILE_CONSTRUCTOR` | Tile plan and region of interest. |
| `max_tile_voxels` | `--max_tile_voxels`, else 300 000 000 | Most voxels one tile may read, halo included. |
| `tile_resize` | 1 | Multiplies the voxels counted against `max_tile_voxels`. |
| `timepoints_per_job` | `--timepoints_per_job`, else 5 | Timeframes per timeframe batch. |
| `fuse_shares` | `--fuse_shares`, else 1 | Write jobs per timeframe batch. |
| `diameter`, `niter`, `segmentation_channels`, `flow_threshold`, `cellprob_threshold`, `flow3D_smooth`, `do_3D` | Cellpose defaults | Cellpose-SAM settings. `Utils.cellposeSettings(row, params, prefix)` builds them from a row's `<prefix>diameter`, ... columns. |
| `min_size`, `stitch_threshold` | Cellpose defaults | Passed to every tile's meta, for a workflow's `ext.args` (the module has no input for them). |

The run's parameters `--cellpose_model_path` (custom model), `--storage_options` (remote
images) and `--outdir` (default `labels_output`) are read too.

## Emit

| Name | Type | Description |
| --- | --- | --- |
| `labels` | `tuple(meta, path)` | The label image, every level (`meta.zarr_output`). |
| `versions` | path | `versions.yml` of the ZarrSmith steps. |

## The diagram

`workflow.png` is rendered from `workflow.mmd` (Mermaid, with the cube drawings embedded)
by the [Mermaid CLI](https://github.com/mermaid-js/mermaid-cli):

```bash
mmdc -i workflow.mmd -o workflow.png --size 4000 -b white
```

then scaled to 1200 px wide. Update both files when the subworkflow changes.
