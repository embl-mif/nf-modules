# organoid_cyte

Converts microscopy datasets to OME-Zarr images (or uses an OME-Zarr image as it is,
local or remote, when ZarrSmith reads it), optionally resamples them to a new pixel size,
segments each image with Cellpose-SAM (tile by tile when it is larger than one tile, the
labels merged across tile borders) into one multiscale label image whose pyramid follows
the image, and measures the labels against the image, writing one features CSV per dataset.

Rows with a `pixel_size` (or every row, with `--pixel_size`) are resampled first: segmentation
and features then run on the resampled image, so the labels have its pixel size and every
pixel-based setting (tile sizes, `cellpose_diameter`, ROI in voxels) refers to the resampled
grid. This workflow replaces `resample_organoid_cyte`.

Time-lapses are segmented in timeframe batches: `timepoints_per_job` consecutive
timeframes per job. Labels are merged across tile borders within each timeframe, and
the label image of one image is written by several ZarrSmith jobs in parallel.

ZarrSmith runs from the modules' conda environments, pinned to a commit of its `main`
branch until the next release (see [conf/modules.config](../../conf/modules.config)).

## Steps

1. `PREPARE_IMAGES` (subworkflow) – an OME-Zarr input is checked (`CHECK_INPUT`,
   metadata only) and used as it is; `CONVERSION` converts the other inputs
   (`zarrsmith convert`), and OME-Zarr inputs whose row asks for a changed copy (e.g.
   `chunk_size`) or that ZarrSmith cannot read as they are. A remote OME-Zarr (`https://`,
   `s3://`, `gs://`) is never converted: every step reads it in place. A conversion is
   skipped if its output already exists. See [Conversion](#1-conversion-zarrsmith-convert).
2. `RESAMPLE` – write a local copy of the converted (or remote) OME-Zarr with the new
   pixel size (`zarrsmith resample`). Only for rows with a `pixel_size` (or with
   `--pixel_size` set). Skipped if the store already exists. See [Resampling](#2-resampling-zarrsmith-resample).
3. `CELLPOSE_SAM_SEGMENTATION` (subworkflow) – segment the image with Cellpose-SAM into
   one label image (`labels_output`): ZarrSmith plans tiles sized to GPU memory. An image
   that fits one tile (and one timeframe batch) is one Cellpose job that writes the label
   image itself. Otherwise Cellpose-SAM runs one GPU job per tile and timeframe batch,
   labels are stitched across tile borders per timeframe, and ZarrSmith writes them into
   one label image in parallel jobs, then builds its pyramid. Its steps, inputs and
   diagram: [subworkflow README](../../subworkflows/local/cellpose_sam_segmentation/README.md).
4. `ORGANOIDCYTE_FEATURE_EXTRACTION` – measure the label image against the (resampled) image
   (`skimage.measure.regionprops`, intensity percentiles and local background) and
   write a features CSV. Runs per dataset once its label image is complete.

![organoid_cyte, per dataset: the input CSV gives one dataset per row. A remote OME-Zarr image is read in place; any other input is converted by CONVERSION. When a pixel size is given, RESAMPLE writes a resampled OME-Zarr image; otherwise the image is used as it is. That image goes to the CELLPOSE_SAM_SEGMENTATION subworkflow, which returns one label image. ORGANOIDCYTE_FEATURE_EXTRACTION measures the label image against the intensities of the image that was segmented and writes the features CSV.](workflow.png)

Large cubes are whole OME-Zarr images; the box with double side bars is the subworkflow, drawn in detail in its [README](../../subworkflows/local/cellpose_sam_segmentation/README.md). Datasets run in parallel. `workflow.png` is rendered from `workflow.mmd` with the [Mermaid CLI](https://github.com/mermaid-js/mermaid-cli) (`mmdc -i workflow.mmd -o workflow.png --size 3000 -b white`), then scaled to 60 %.

## Input CSV

One dataset per row. Only `input` is mandatory. Every other column, except
`dataset_id`, the output paths and `max_size(MB)`, is also a parameter of the
same name in `nextflow.config`: a blank cell takes that parameter (its default
there, or `--<column>` on the command line), and a parameter left at `null`
leaves the module's own default, as listed below. Paths containing commas must be CSV-quoted. A relative
`input` is resolved against the CSV's own directory; every output column
(`output`, `resampled_output`, `labels_output`, `features_output`) must be an **absolute**
path, or blank to use the default.

### General

| CSV column | Required | Default if not set | Description |
| --- | --- | --- | --- |
| `input` | **yes** | – | Path to the input microscopy dataset or OME-Zarr image, or the address of a remote OME-Zarr (`https://`, `s3://`, `gs://`), read in place: the conversion columns are then ignored. |
| `dataset_id` | no | `<input basename>_<row number>` | Identifier used in task names and default output names. Keep it unique within the CSV. |

### 1. Conversion (`zarrsmith convert`)

Convert the input into the OME-Zarr used by every later step. All columns are
optional; unset ones are not passed to `zarrsmith`, so its own defaults apply. The
pyramid of the final label OME-Zarr follows that of the image.

**An OME-Zarr input is used as it is** when ZarrSmith reads it and its row sets no
column that changes the data: every column below except `output`, `microscope` and
`num_workers`, and `drop_singleton` only when `true`. A quick check reads its metadata
first, and stops the run with what to change if it is a plate or well instead of an
image, or lacks a resolution level or channel the row asks for. Setting one of those
columns (e.g. `chunk_size`) asks for a converted copy instead. The run log says, for
each row, `used as it is` or `converted (<why>)`. Details:
[PREPARE_IMAGES](../../subworkflows/local/prepare_images/README.md).

| CSV column | Default if not set | Description |
| --- | --- | --- |
| `convert` | `--convert` (`auto`) | `auto`: use an OME-Zarr input as it is when possible (see above); `always`: convert it anyway, e.g. for ZarrSmith's chunking; `never`: use it as it is, and stop if that is not possible. A microscope file is always converted. |
| `output` | `<dataset_id>.ome.zarr` in the work dir | Path of the converted OME-Zarr. Absolute path to keep it. Skipped if the image already exists. Unused when the input is used as it is. |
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

### 2. Resampling (`zarrsmith resample`)

| CSV column | Default if not set | Description |
| --- | --- | --- |
| `pixel_size` | `--pixel_size`, else no resampling | New pixel size in the dataset units (usually µm): one value for every spatial axis (`1`), or three in Z Y X order (`1 0.5 0.5`). |
| `resampled_output` | `<dataset_id>_resampled.ome.zarr` in the work dir | Path of the resampled OME-Zarr. Absolute path to keep it. Skipped if the store already exists. |
| `fast` | `false` | `true` to read from the coarsest pyramid level still fine enough instead of level 0: much less data when shrinking, but keeps the aliasing of that level. |
| `include_groups` | `true` | `false` to skip image subgroups. |
| `include_labels` | `true` | `false` to skip labels stored in the image. |

`num_workers` (writer threads) is shared with the conversion step. The copy keeps the
compression and number of levels of the converted image. Images use linear interpolation
with anti-aliasing on shrinking axes; labels use nearest neighbour. See
[RESAMPLE](../../modules/local/resample/README.md).

### 3. Cellpose-SAM segmentation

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
| `cellpose_channels` | the first 3 channels | Channel indices to segment (`;`, `,` or space-separated). Cellpose-SAM uses at most 3. |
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
| `labels_output` | `<outdir>/masks/<dataset_id>_merged_mask.ome.zarr` | Path of the final label OME-Zarr, on a filesystem every job sees. |
| `timepoints_per_job` | `--timepoints_per_job` (`5`) | Time-lapses: the number of consecutive timeframes in a timeframe batch, segmented by one Cellpose job (per tile) and written by one ZarrSmith write job. A Cellpose job reads, segments and writes one timeframe at a time, so this sets its run time, not its memory. |
| `fuse_shares` | `--fuse_shares` (`1`) | Write jobs per timeframe batch, each writing a share of the regions of level 0 (for one large image). |

The fusion jobs write the merged labels directly to `labels_output`: `allocate`
replaces an existing label image, the `write` jobs fill level 0, and the pyramid, which
follows the image from `resolution_level` on, is built once ZarrSmith has a record
of every write job (`<labels_output name>.write_regions/`, next to it). If a write
job failed, the pyramid step lists the missing timeframes or shares; relaunch with
`-resume` to rerun only those jobs.

### 4. Feature extraction

The intensity image is the converted (or resampled) OME-Zarr and the labels are the final
label OME-Zarr; neither needs to be given. All columns are optional.

| CSV column | Default if not set | Description |
| --- | --- | --- |
| `features_output` | `<outdir>/measurements/<dataset_id>_features.csv` | Path of the features CSV. |
| `intensity_resolution_level` | `--intensity_resolution_level` (`0`) | Pyramid level read from the converted (or resampled) image. |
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

Resampled to 1 × 0.5 × 0.5 µm (Z Y X) before segmentation:

```csv
dataset_id,input,microscope,pixel_size,resampled_output,cellpose_diameter,cellpose_channels
sample_03,/g/mif-hd/shared/data/sample_03.ome.tiff,opera,1 0.5 0.5,/scratch/user/zarr/sample_03_iso.ome.zarr,30,0
```

A remote OME-Zarr time-lapse, in timeframe batches of 10 timeframes:

```csv
dataset_id,input,tile_size_x,tile_size_y,tile_overlap,cellpose_diameter,timepoints_per_job
embryo_01,s3://bucket/embryo_01.ome.zarr,1024,1024,64,30,10
```

## Parameters

| Parameter | Default | Purpose |
| --- | --- | --- |
| `--input_csv` | – (required) | Input CSV. |
| `--pixel_size` | none | Pixel size for rows with an empty `pixel_size`, e.g. `1` or `"1 0.5 0.5"`. Leave unset to resample only the rows that give one. |
| `--outdir` | `results` | Base directory for the default label OME-Zarr (`<outdir>/masks`) and features CSV (`<outdir>/measurements`). |
| `--label_offset_step` | `1000000` | Label-ID offset between tiles while stitching (one default for every workflow, in `conf/modules.config`). Must exceed the largest label Cellpose gives one tile; LOCAL_LABEL_MATCHER stops if a tile has more. The final labels are numbered 1..N, so it does not show in the output. |
| `--multicut_beta` | `0.5` | `LABEL_SOLVER` edge-cut trade-off. |
| `--cellpose_model_path` | none | Custom pretrained Cellpose model. Defaults to Cellpose-SAM. |
| `--<column>` | see `nextflow.config` | The value for every row whose CSV cell is blank, for each column above (e.g. `--do_3D true`, `--cellpose_flow3D_smooth 2`). Set defaults: `drop_singleton false`, `fast false`, `resolution_level 0`, `use_physical_units false`, `do_3D false`, `cellpose_flow3D_smooth 1`, `cellpose_min_size 15`, `cellpose_halo 20`, `intensity_resolution_level 0`, `labels_resolution_level 0`; every other one is `null` (module default). |
| `--timepoints_per_job` | `5` | Time-lapses: timeframes per timeframe batch (one Cellpose job per tile, one write job), when a row has none. |
| `--fuse_shares` | `1` | Write jobs per timeframe batch, when a row has none. |
| `--storage_options` | none | JSON fsspec options for remote images, e.g. `'{"endpoint_url": "https://s3.example.org"}'` or `'{"profile": "lab"}'`. See [Remote images](#remote-images). |

## Remote images

An `input` at `https://`, `s3://` or `gs://` must be an OME-Zarr. It is not converted
or copied: tiling, segmentation, the pyramid of the labels and the measurements read
it in place, so only the levels and tiles they need are downloaded. Outputs are
always local paths.

- Public S3 buckets are read anonymously when no AWS credentials are set.
- Another S3 service, an AWS profile or a requester-pays bucket: `--storage_options`.
- Private data: never put credentials in the CSV, `--storage_options` or a config
  (ZarrSmith refuses credential keys there). Keep them in an AWS profile
  (`~/.aws`, then `--storage_options '{"profile": "NAME"}'`) or in the environment
  of the jobs; ask your cluster admins how to provide them to batch jobs.
- Remote images need ZarrSmith 0.7.1 or later in every step that reads them (the images in
  `conf/modules.config`). `gs://` also needs `gcsfs`, which those images do not include:
  read a public Google Cloud bucket over `https://storage.googleapis.com/<bucket>/...` instead.
- Plain `https://` object storage works for reading one image; reading large levels
  over the network is slower than from the cluster filesystem, so segment at a
  coarser `resolution_level` to try a dataset first.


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
