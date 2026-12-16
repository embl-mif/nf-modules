# resample_organoid_cyte

Same as [organoid_cyte](../organoid_cyte/README.md), with a resampling step after conversion:
converts microscopy datasets to OME-Zarr, changes their pixel size, segments each
image tile by tile with Cellpose-SAM, merges labels across tile borders into one
multiscale label OME-Zarr, and measures the labels against the image, writing one
features CSV per dataset.

Segmentation and features run on the resampled image, so the labels have its pixel
size and every pixel-based setting (tile sizes, `cellpose_diameter`, ROI in voxels)
refers to the resampled grid. A row without a pixel size is not resampled: it is
segmented and measured on the converted image, exactly as in `organoid_cyte`.

An `input` can also be a remote OME-Zarr (`https://`, `s3://`, `gs://`): it is not
converted, and is resampled (or segmented and measured) in place. Time-lapses are
segmented and fused in batches of timepoints. Both work as in
[organoid_cyte](../organoid_cyte/README.md#remote-images) and need a ZarrSmith release
after 0.7.0.

## Steps

1. `PREPARE_IMAGES` (subworkflow) – an OME-Zarr input is used as it is, after a check of
   its metadata; other inputs are converted by `CONVERSION` (`zarrsmith convert`),
   as in [organoid_cyte](../organoid_cyte/README.md#1-conversion-zarrsmith-convert). A
   remote OME-Zarr input is never converted.
2. `RESAMPLE` – write a local copy of the converted (or remote) OME-Zarr with
   the new pixel size (`zarrsmith resample`). Only for rows with a `pixel_size` (or with
   `--pixel_size` set). Skipped if the store already exists.
3. `CELLPOSE_SAM_SEGMENTATION` (subworkflow) – segment the image tile by tile with
   Cellpose-SAM and merge the tiles into one label image (`labels_output`): ZarrSmith
   plans tiles sized to GPU memory, Cellpose-SAM runs one GPU job per tile and timeframe
   batch, labels are stitched across tile borders per timeframe, and ZarrSmith writes
   them into one label image in parallel jobs, then builds its pyramid. Its steps,
   inputs and diagram: [subworkflow README](../../subworkflows/local/cellpose_sam_segmentation/README.md).
4. `ORGANOIDCYTE_FEATURE_EXTRACTION` – measure the labels against the (resampled) image
   and write a features CSV.

![resample_organoid_cyte, per dataset: the input CSV gives one dataset per row. A remote OME-Zarr image is read in place; any other input is converted by CONVERSION. When a pixel size is given, RESAMPLE writes a resampled OME-Zarr image; otherwise the image is used as it is. That image goes to the CELLPOSE_SAM_SEGMENTATION subworkflow, which returns one label image. ORGANOIDCYTE_FEATURE_EXTRACTION measures the label image against the intensities of the image that was segmented and writes the features CSV.](workflow.png)

Large cubes are whole OME-Zarr images; the box with double side bars is the subworkflow, drawn in detail in its [README](../../subworkflows/local/cellpose_sam_segmentation/README.md). Datasets run in parallel. `workflow.png` is rendered from `workflow.mmd` with the [Mermaid CLI](https://github.com/mermaid-js/mermaid-cli) (`mmdc -i workflow.mmd -o workflow.png --size 3000 -b white`), then scaled to 60 %.

## Input CSV

One dataset per row. Only `input` is mandatory. Every other column, except
`dataset_id`, the output paths and `max_size(MB)`, is also a parameter of the
same name in `nextflow.config`: a blank cell takes that parameter (its default
there, or `--<column>` on the command line), and a parameter left at `null`
leaves the module's own default, as listed below. Paths containing commas must be CSV-quoted. Every output
column (`output`, `resampled_output`, `labels_output`, `features_output`)
must be an **absolute** path, or blank to use the default.

### General

| CSV column | Required | Default if not set | Description |
| --- | --- | --- | --- |
| `input` | **yes** | – | Path to the input microscopy dataset. |
| `dataset_id` | no | `<input basename>_<row number>` | Identifier used in task names and default output names. Keep it unique within the CSV. |

### 1. Conversion (`zarrsmith convert`)

Same columns as [organoid_cyte](../organoid_cyte/README.md#1-conversion-zarrsmith-convert):
`output`, `microscope`, `chunk_size`, `max_size(MB)`, `scene_index`, `zarr_format`,
`num_levels`, `downscale_factor`, `subset`, `channel_names`, `channel_colors`,
`shards`, `shard_target_mb`, `shard_exclude_axes`, `num_workers`, `drop_singleton`, and
`convert`. `output` defaults to `<dataset_id>.ome.zarr` in the work dir. An OME-Zarr input
is used as it is unless its row sets a column that changes the data, as in organoid_cyte.

### 2. Resampling (`zarrsmith resample`)

| CSV column | Default if not set | Description |
| --- | --- | --- |
| `pixel_size` | `--pixel_size`, else no resampling | New pixel size in the dataset units (usually µm): one value for every spatial axis (`1`), or three in Z Y X order (`1 0.5 0.5`). |
| `resampled_output` | `<dataset_id>_resampled.ome.zarr` in the work dir | Path of the resampled OME-Zarr. Absolute path to keep it. Skipped if the store already exists. |
| `fast` | `false` | `true` to read from the coarsest pyramid level still fine enough instead of level 0: much less data when shrinking, but keeps the aliasing of that level. |
| `include_groups` | `true` | `false` to skip image subgroups. |
| `include_labels` | `true` | `false` to skip labels stored in the image. |

`num_workers` (writer threads) is shared with the conversion step.

The copy keeps the compression and number of levels of the converted image. Images
use linear interpolation with anti-aliasing on shrinking axes; labels use nearest
neighbour. See [RESAMPLE](../../modules/local/resample/README.md).

### 3. Cellpose-SAM segmentation

Same columns as [organoid_cyte](../organoid_cyte/README.md#2-tiled-cellpose-sam-segmentation):
`tile_size_x`, `tile_size_y`, `tile_size_z`, `max_tile_voxels`, `tile_resize`, `tile_overlap`, `resolution_level`,
`use_physical_units`, `x_min` ... `z_max`, `cellpose_channels`, `cellpose_diameter`,
`cellpose_niter`, `cellpose_flow_threshold`, `cellpose_cellprob_threshold`,
`cellpose_flow3D_smooth` (default `1`), `cellpose_min_size` (default `15`),
`cellpose_halo`, `do_3D`, `timepoints_per_job`, `fuse_shares`, and `labels_output` (default
`<outdir>/masks/<dataset_id>_merged_mask.ome.zarr`, on a filesystem every job sees).

### 4. Feature extraction

Same columns as [organoid_cyte](../organoid_cyte/README.md#3-feature-extraction):
`features_output` (default `<outdir>/measurements/<dataset_id>_features.csv`),
`intensity_resolution_level`, `labels_resolution_level`, `channels`,
`extra_properties`, `extra_intensity_properties`, `intensity_percentiles`,
`background_radius`.

### Example

```csv
dataset_id,input,microscope,output,pixel_size,resampled_output,tile_size_x,tile_size_y,tile_overlap,cellpose_diameter,cellpose_channels,labels_output,channels,features_output
sample_01,/g/mif-hd/shared/data/sample_01.ome.tiff,opera,/scratch/user/zarr/sample_01.ome.zarr,1 0.5 0.5,/scratch/user/zarr/sample_01_iso.ome.zarr,2048,2048,128,30,0,/scratch/user/masks/sample_01_mask.ome.zarr,0;1,/scratch/user/features/sample_01.csv
sample_02,/g/mif-hd/shared/data/sample_02.ome.tiff,opera,,1,,,,,25,0,,,
```

## Parameters

| Parameter | Default | Purpose |
| --- | --- | --- |
| `--input_csv` | – (required) | Input CSV. |
| `--pixel_size` | none | Pixel size for rows with an empty `pixel_size`, e.g. `1` or `"1 0.5 0.5"`. Leave unset to resample only the rows that give one. |
| `--outdir` | `results` | Base directory for the default labels (`<outdir>/masks`) and features CSV (`<outdir>/measurements`). |
| `--label_offset_step` | `1000000` | Label-ID offset between tiles while stitching (one default for every workflow, in `conf/modules.config`). Must exceed the largest label Cellpose gives one tile; LOCAL_LABEL_MATCHER stops if a tile has more. The final labels are numbered 1..N, so it does not show in the output. |
| `--multicut_beta` | `0.5` | `LABEL_SOLVER` edge-cut trade-off. |
| `--cellpose_model_path` | none | Custom pretrained Cellpose model. Defaults to Cellpose-SAM. |
| `--<column>` | see `nextflow.config` | The value for every row whose CSV cell is blank, for each column above (e.g. `--do_3D true`, `--cellpose_flow3D_smooth 2`). Set defaults: `drop_singleton false`, `fast false`, `resolution_level 0`, `use_physical_units false`, `do_3D false`, `cellpose_flow3D_smooth 1`, `cellpose_min_size 15`, `cellpose_halo 20`, `intensity_resolution_level 0`, `labels_resolution_level 0`; every other one is `null` (module default). |
| `--timepoints_per_job` | `5` | Time-lapses: timepoints per Cellpose job (per tile) and per fusion job, when a row has none. |
| `--fuse_shares` | `1` | Fusion jobs per batch of timepoints, when a row has none. |
| `--storage_options` | none | JSON fsspec options for remote images. See [organoid_cyte](../organoid_cyte/README.md#remote-images). |

## Running the workflow

```bash
module load Nextflow/25.10.1

nextflow run /path/to/nf-modules/workflows/resample_organoid_cyte/main.nf \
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

Per-tile segmentations are kept only in the Nextflow work directory; relaunch with
`-resume` to reuse finished tiles, and clean the work directory once the results
are checked.
