# organoid_cyte

Converts microscopy datasets to OME-Zarr, tiles each converted image, segments
every tile with Cellpose-SAM, matches and merges labels across tile borders
into one multiscale label OME-Zarr whose pyramid follows the converted image,
and finally measures the labels against the converted image, writing one
features CSV per dataset.

## Steps

1. `ZARRSMITH_CONVERSION` – convert the input to OME-Zarr (`zarrsmith convert`). Skipped
   if the store already exists.
2. `TILED_CELLPOSE_SAM_ZARR` (subworkflow) – segment the converted image tile
   by tile and merge the result into the final label OME-Zarr (`labels_output`):
   1. `TILE_CONSTRUCTOR` – plan the tile grid with ZarrSmith (tile sizes, or
      `max_tile_voxels`, and an optional ROI), with every tile's forward neighbours.
   2. `CELLPOSE_SAM_ZARR_MIF` – segment every tile on a GPU. With `-resume`,
      tiles already segmented in a previous run are reused (see
      [Tile segmentations](#tile-segmentations)).
   3. `LOCAL_LABEL_MATCHER` – match labels between neighbouring tiles.
   4. `LABEL_SOLVER` – solve the label-matching graph into a global mapping.
   5. `ZARRSMITH_FUSE_LABELS` – fuse the tiles into one `uint32` label image with
      `zarrsmith fuse-labels`, renumbered by the global mapping, its pyramid sampled
      (never averaged) to follow the source image.
3. `ORGANOIDCYTE_FEATURE_EXTRACTION` – measure the label OME-Zarr against the
   converted OME-Zarr (`skimage.measure.regionprops`) and write a features CSV.
   Runs per dataset once its labels are complete.

## Input CSV

One dataset per row. Only `input` is mandatory. Every other column, except
`dataset_id`, the output paths and `max_size(MB)`, is also a parameter of the
same name in `nextflow.config`: a blank cell takes that parameter (its default
there, or `--<column>` on the command line), and a parameter left at `null`
leaves the module's own default, as listed below. Paths containing commas must be CSV-quoted. A relative
`input` is resolved against the CSV's own directory; every output column
(`output`, `labels_output`, `features_output`) must be an **absolute**
path, or blank to use the default.

### General

| CSV column | Required | Default if not set | Description |
| --- | --- | --- | --- |
| `input` | **yes** | – | Path to the input microscopy dataset. |
| `dataset_id` | no | `<input basename>_<row number>` | Identifier used in task names and default output names. Keep it unique within the CSV. |

### 1. Conversion (`zarrsmith convert`)

Convert the input into the OME-Zarr used by every later step. All columns are
optional; unset ones are not passed to `zarrsmith`, so its own defaults apply. The
pyramid of the final label OME-Zarr follows that of the converted image.

| CSV column | Default if not set | Description |
| --- | --- | --- |
| `output` | `<dataset_id>.ome.zarr` in the work dir | Path of the converted OME-Zarr. Absolute path to keep it. Skipped if the store already exists. |
| `microscope` | auto-detected by zarrsmith | Microscope/format of the input (`luxendo`, `opera`, `viventis`, `zeiss`, `zarrv04`, `zarr`, `scape`). |
| `chunk_size` | derived by zarrsmith | Chunk size in `TCZYX` order (or the axes present), space-separated, e.g. `1 1 1 512 512`. Takes precedence over `max_size(MB)`. |
| `max_size(MB)` | zarrsmith default | Maximum chunk size in MB. Ignored if `chunk_size` is set. |
| `scene_index` | zarrsmith default | Scene to convert for multi-scene files (`.czi`). |
| `zarr_format` | zarrsmith default | `2` (NGFF 0.4) or `3` (NGFF 0.5). |
| `num_levels` | zarrsmith default | Number of pyramid levels. |
| `downscale_factor` | zarrsmith default | Pyramid downsampling factor: one value (isotropic) or three (`Z Y X`). |
| `subset` | none (whole image) | Crop before building the pyramid, e.g. `y=10:100:2;x=20:80`. |
| `channel_names` | zarrsmith default | Channel names, space- or comma-separated. |
| `channel_colors` | zarrsmith default | Channel colours (hex or matplotlib names). |
| `shards` | `auto` (zarr v3) | Shard shape, `auto`, or `none` to disable sharding. |
| `shard_target_mb` | zarrsmith default (1024) | Target shard size when `shards` is `auto`. |
| `shard_exclude_axes` | `t c` | Axes never merged into a shard; `none` lets every axis merge. |
| `num_workers` | zarrsmith default | Threads used to write the zarr. |
| `drop_singleton` | `false` (workflow default) | Drop singleton `t`/`c`/`z` axes. Kept `false` here (zarrsmith's own default is `true`) because downstream steps expect the full axis layout. |

See [conv_cellpose](../conv_cellpose/README.md) for more detail on these
columns.

### 2. Tiled Cellpose-SAM segmentation

All columns are optional.

**Tiling and region of interest**

| CSV column | Default if not set | Description |
| --- | --- | --- |
| `tile_size_x`, `tile_size_y`, `tile_size_z` | cut by ZarrSmith to fit `max_tile_voxels` | Tile size per axis: whole voxels, or any size (e.g. `60.5`) with `use_physical_units`. An axis without one is split only as much as `max_tile_voxels` needs. |
| `max_tile_voxels` | `--max_tile_voxels`, else 300000000 | Most voxels one Cellpose tile may read, halo included (300 M fits the first attempt of the `gpu` label in `conf/embl_hd.config`). |
| `tile_resize` | 1 | Multiplies the voxels counted against `max_tile_voxels` (`tile_resize ** ndim`), e.g. when the budget was measured on rescaled tiles. |
| `tile_overlap` | `0` | Overlap between neighbouring tiles. |
| `resolution_level` | `--resolution_level` (`0`) | Pyramid level used for tiling and segmentation. |
| `use_physical_units` | `false` | `true` to interpret tile sizes, overlap and ROI in physical units instead of voxels. |
| `x_min`, `x_max`, `y_min`, `y_max`, `z_min`, `z_max` | whole image | Restrict processing to a region of interest. Cropped masks cannot be converted by the labels step if the shape no longer matches the image, so avoid combining an ROI with the label conversion unless tested. |

**Cellpose-SAM**

| CSV column | Default if not set | Description |
| --- | --- | --- |
| `cellpose_channels` | all channels | Channel indices to segment (`;`, `,` or space-separated). |
| `cellpose_diameter` | auto-estimated by Cellpose | Expected cell diameter in pixels. |
| `cellpose_niter` | Cellpose default | Number of mask-reconstruction iterations. |
| `cellpose_flow_threshold` | `0.4` | Cellpose flow-error threshold. |
| `cellpose_cellprob_threshold` | `0.0` | Cellpose cell-probability threshold. |
| `cellpose_flow3D_smooth` | `--cellpose_flow3D_smooth` (`1`) | Sigma of the smoothing of the 3D flows (only with `do_3D`; `0` = none). With `0`, a 3D test at anisotropy 3.4 left holes running along z through about 15% of the cells. |
| `cellpose_min_size` | `--cellpose_min_size` (`15`) | Smallest object kept, in voxels of the segmented level. |
| `cellpose_halo` | `20` | Extra context around each tile (same units as the tile size) so cells at tile borders are segmented properly. |
| `do_3D` | `false` | `true` to force 3D segmentation; otherwise the mode is chosen from the image anisotropy. |

**Final labels**

| CSV column | Default if not set | Description |
| --- | --- | --- |
| `labels_output` | `<outdir>/masks/<dataset_id>_merged_mask.ome.zarr` | Path of the final label OME-Zarr. |

`ZARRSMITH_FUSE_LABELS` writes the merged labels directly to `labels_output`. Their
pyramid follows the image from `resolution_level` on. An existing store at
`labels_output` is replaced when the step runs.

### 3. Feature extraction

The intensity image is the converted OME-Zarr and the labels are the final
label OME-Zarr; neither needs to be given. All columns are optional.

| CSV column | Default if not set | Description |
| --- | --- | --- |
| `features_output` | `<outdir>/measurements/<dataset_id>_features.csv` | Path of the features CSV. |
| `intensity_resolution_level` | `--intensity_resolution_level` (`0`) | Pyramid level read from the converted image. |
| `labels_resolution_level` | `--labels_resolution_level` (`0`) | Pyramid level read from the labels. The extent at both levels must match. |
| `channels` | every channel | Intensity channel indices to measure (`;`, `,` or space-separated). |
| `extra_properties` | none | Extra `regionprops` properties, e.g. `inertia_tensor_eigvals feret_diameter_max`. |
| `extra_intensity_properties` | none | Extra `regionprops` properties that need an intensity image, e.g. `weighted_centroid`. |
| `intensity_percentiles` | `25;75` | Percentiles (0–100) of each label's pixel intensities, per channel, e.g. `5;25;50;75;95`. The standard deviation and coefficient of variation are always measured. |
| `background_radius` | `5` | Width of the ring of unlabelled pixels around each label used as its local background for the background, signal-to-background and signal-to-noise columns, in multiples of that label's equivalent radius. `0` disables these columns. |

See [ORGANOIDCYTE_FEATURE_EXTRACTION](../../modules/local/organoidcyte_feature_extraction/README.md) for the full list of
measured properties and the output column naming.

### Example

```csv
dataset_id,input,microscope,output,chunk_size,tile_size_x,tile_size_y,tile_overlap,cellpose_diameter,cellpose_channels,do_3D,labels_output,channels,features_output
sample_01,/g/mif-hd/shared/data/sample_01.ome.tiff,opera,/scratch/user/zarr/sample_01.ome.zarr,1 1 1 512 512,2048,2048,128,30,0,False,/scratch/user/masks/sample_01_mask.ome.zarr,0;1,/scratch/user/features/sample_01.csv
sample_02,/g/mif-hd/shared/data/sample_02.ome.tiff,opera,,,,,,25,0,False,,,
```

## Parameters

| Parameter | Default | Purpose |
| --- | --- | --- |
| `--input_csv` | – (required) | Input CSV. |
| `--outdir` | `results` | Base directory for the default label OME-Zarr (`<outdir>/masks`) and features CSV (`<outdir>/measurements`). |
| `--label_offset_step` | `1000000` | Label-ID offset between tiles while stitching. Must exceed the largest per-tile label count. The final labels are numbered 1..N, so it does not show in the output. |
| `--multicut_beta` | `0.5` | `LABEL_SOLVER` edge-cut trade-off. |
| `--cellpose_model_path` | none | Custom pretrained Cellpose model. Defaults to Cellpose-SAM. |
| `--<column>` | see `nextflow.config` | The value for every row whose CSV cell is blank, for each column above (e.g. `--do_3D true`, `--cellpose_flow3D_smooth 2`). Set defaults: `drop_singleton false`, `resolution_level 0`, `use_physical_units false`, `do_3D false`, `cellpose_flow3D_smooth 1`, `cellpose_min_size 15`, `cellpose_halo 20`, `intensity_resolution_level 0`, `labels_resolution_level 0`; every other one is `null` (module default). |

## Tile segmentations

Per-tile segmentations are kept only in the Nextflow work directory. Relaunch
with `-resume` (from the same launch directory, without cleaning the work
directory) to reuse tiles that already finished. They are not cleaned up
automatically: once the final labels and features are checked, remove them
with `nextflow clean` or by deleting the work directory.

## Running the workflow

```bash
module load Nextflow/25.10.1

nextflow run /path/to/nf-modules/workflows/organoid_cyte/main.nf \
    -lib /path/to/nf-modules/lib \
    --input_csv /path/to/input.csv \
    --cellpose_model_path /g/mif-hd/shared/cellpose_models/cpsam \
    -resume
```

For batch submission, update the marked values in `template_run.sh`, create
the log directory, and submit:

```bash
mkdir -p logs
sbatch template_run.sh
```
