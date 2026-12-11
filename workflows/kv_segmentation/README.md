# kv_segmentation

Two Cellpose-SAM segmentations of each dataset, one per stain: **nuclei** from DAPI and
**cells** from phalloidin. Each row of the input CSV is one dataset, and all rows run in
parallel.

1. Every input is converted to OME-Zarr with ZarrSmith: a Zeiss CZI, or an OME-Zarr such as the
   light-sheet (SPIM) exports. ZarrSmith picks the reader from the input. The converted image
   gets a pyramid of 3 levels, with a factor 2 along z, y and x between them.
2. The converted image is resampled once, from full resolution, to isotropic voxels
   (`pixel_size`, 0.4 micrometer by default). The resampling keeps the pyramid, so the levels
   are 0.4, 0.8 and 1.6 micrometer. This image is saved.
3. Tiled Cellpose-SAM segments the nuclei and the cells in 3D, on pyramid level 1 (0.8 µm).
4. The labels are brought to the image's level 0 (nearest neighbour), and their pyramid gets
   the same 3 levels as the image.
5. Every object is measured against every channel, at level 0.
6. The objects touching the image border are dropped from the labels and the feature tables.

The labels and features of every object, and the filtered ones, are both saved: see
[Outputs](#outputs). The defaults are the best settings found on a confocal CZI: see
[Default settings](#default-settings).

## Steps

| # | Step | Module |
| --- | --- | --- |
| 1 | Convert the input to OME-Zarr, with a pyramid | `ZARRSMITH_CONVERSION` |
| 2 | Resample to `pixel_size`, keeping the pyramid | `ZARRSMITH_RESAMPLE` as `RESAMPLE_IMAGE` |
| 3a | Tiled Cellpose-SAM on the nuclei channel (DAPI) | `TILED_CELLPOSE_SAM_ZARR` as `TILED_NUCLEI` |
| 3b | Tiled Cellpose-SAM on the cells channel (phalloidin) | `TILED_CELLPOSE_SAM_ZARR` as `TILED_CELLS` |
| 4a | Nuclei labels to `pixel_size` | `ZARRSMITH_RESAMPLE` as `RESAMPLE_NUCLEI_LABELS` |
| 4b | Cell labels to `pixel_size` | `ZARRSMITH_RESAMPLE` as `RESAMPLE_CELLS_LABELS` |
| 4c | Rebuild the nuclei labels pyramid | `ZARRSMITH_PYRAMID` as `PYRAMID_NUCLEI_LABELS` |
| 4d | Rebuild the cell labels pyramid | `ZARRSMITH_PYRAMID` as `PYRAMID_CELLS_LABELS` |
| 5a | Measure every nucleus against every channel | `ZARRSMITH_FEATURE_EXTRACTION` as `FEATURES_NUCLEI` |
| 5b | Measure every cell against every channel | `ZARRSMITH_FEATURE_EXTRACTION` as `FEATURES_CELLS` |
| 6a | Drop the nuclei touching the image border | `ZARRSMITH_FILTER` as `BORDER_NUCLEI` |
| 6b | Drop the cells touching the image border | `ZARRSMITH_FILTER` as `BORDER_CELLS` |

`TILED_CELLPOSE_SAM_ZARR` plans the tiles (`TILE_CONSTRUCTOR`), runs Cellpose on each, merges the
objects cut by a tile edge (`LOCAL_LABEL_MATCHER`, `LABEL_SOLVER`) and fuses the tiles
(`ZARRSMITH_FUSE_LABELS`). A 40x confocal stack fits in one tile.

The 0.8 µm labels go to 0.4 µm by resampling. `zarrsmith pyramid` only builds the coarser
levels from a finer one, so it cannot fill level 0 of a store allocated from the image. The
fused labels start at the segmented level, so they have one level fewer than the image, and
the resampling keeps that count. `zarrsmith pyramid` then rebuilds all 3 levels from level 0.

## Outputs

| Output | Default path | Content |
| --- | --- | --- |
| Image | `<outdir>/resampled/<dataset_id>_resampled.ome.zarr` | The image at `pixel_size`, with its pyramid |
| Labels | `<outdir>/labels/<dataset_id>_<seg>_all_labels.ome.zarr` | Every object, on the image's grid and pyramid |
| Features | `<outdir>/measurements/<dataset_id>_<seg>_all_features.csv` | One row per object |
| Filtered labels | `<outdir>/labels/<dataset_id>_<seg>_filt_labels.ome.zarr` | The objects off the image border, numbered 1..N |
| Filtered features | `<outdir>/measurements/<dataset_id>_<seg>_filt_features.csv` | One row per kept object |

`<seg>` is `nuclei` or `cells`. In the filtered table, `label` is the object's value in the
filtered labels, and `original_label` its value in the `_all_` labels. Every label image ends
with `_labels.ome.zarr`. An output path given in the CSV must be absolute, and a labels path
must end with `_labels.ome.zarr` too.

The upsampled labels match the image's grid when its level-0 size is even along each axis,
like the 40x confocal stacks (210 × 354 × 354 at 0.4 µm). Otherwise they are one voxel larger
along that axis. They start at the same origin either way, so they overlay.

The intermediates stay in the Nextflow work directory: the converted OME-Zarr, the Cellpose
tiles, and the fused labels at 0.8 µm (`<dataset_id>_merged_labels.ome.zarr`).

## Input CSV

Only `input` is required. A blank cell takes the parameter of the same name: either the
default in `nextflow.config`, or the value of `--<column>` on the command line. See
`template_samplesheet.csv` for an example.

### Dataset and outputs

| CSV column | Purpose | Default |
| --- | --- | --- |
| `dataset_id` | Name used in task tags, output names and the `dataset_id` column of the feature tables | `<input name>_<row number>` |
| `input` | The CZI file or the OME-Zarr store | required |
| `output` | The converted OME-Zarr, an intermediate | the work directory (`<dataset_id>.ome.zarr`) |
| `resampled_output` | The saved image | `<outdir>/resampled/<dataset_id>_resampled.ome.zarr` |
| `<seg>_all_labels_output` | Labels of every object | `<outdir>/labels/<dataset_id>_<seg>_all_labels.ome.zarr` |
| `<seg>_all_features_output` | Features of every object | `<outdir>/measurements/<dataset_id>_<seg>_all_features.csv` |
| `<seg>_filt_labels_output` | Labels of the objects off the border | `<outdir>/labels/<dataset_id>_<seg>_filt_labels.ome.zarr` |
| `<seg>_filt_features_output` | Features of the objects off the border | `<outdir>/measurements/<dataset_id>_<seg>_filt_features.csv` |

### Conversion (`zarrsmith convert`)

The conversion columns are `microscope`, `scene_index`, `channel_names`, `channel_colors`,
`chunk_size`, `max_size(MB)`, `zarr_format`, `num_levels`, `downscale_factor`, `subset`,
`shards`, `shard_target_mb`, `shard_exclude_axes`, `num_workers` and `drop_singleton`. They work
as in [conv_cellpose](../conv_cellpose/README.md), with these differences in this workflow:

- `drop_singleton` defaults to `true`, so both kinds of input become `c z y x`.
- `microscope` can stay blank, because ZarrSmith detects the reader: `zeiss` for `.czi`, `zarr`
  for an OME-Zarr.
- `num_levels` (default `3`) and `downscale_factor` (default `2`, one value for z, y and x, or
  three in Z Y X order) set the pyramid of the converted image. The resampled image keeps it,
  and the labels get the same one.

### Resampling

| CSV column | Purpose | Default |
| --- | --- | --- |
| `pixel_size` | Voxel size of the saved image and labels, in the units of the dataset (micrometer): one value for all three axes, or three in Z Y X order (`1 0.4 0.4`) | `0.4` |

Every level of the image is resampled from full resolution, with linear interpolation and
anti-aliasing on the axes that shrink. The anti-aliasing also averages out the noise of the
coarser levels: level 1 is what Cellpose segments. The labels are resampled with nearest
neighbour, and their pyramid levels keep one voxel of each block.

### Cellpose (`nuclei_*` and `cells_*`)

The same columns exist for both segmentations. Each one starts with `nuclei_` or `cells_`.

| Column suffix | Purpose | Default nuclei / cells |
| --- | --- | --- |
| `_channels` | Channel index to segment, counted from 0. Several channels (`1;0`) give Cellpose a multi-channel input. | `0` / `1` |
| `_resolution_level` | Pyramid level to segment: 1 is 0.8 µm with the defaults | `1` |
| `_do_3D` | `true`: 3D Cellpose flows. `false`: each plane in 2D, stitched across z. | `true` |
| `_diameter` | Object diameter in voxels of the segmented level. Blank: the Cellpose-SAM default. | blank |
| `_cellprob_threshold` | Cell probability threshold. Lower values give larger objects. | `-1.5` |
| `_flow3D_smooth` | Sigma of the smoothing of the 3D flows. It only has an effect with `_do_3D`. | `2` |
| `_min_size` | Smallest object kept, in voxels of the segmented level: 25 is about 13 µm³ at 0.8 µm | `25` |
| `_niter` | Number of Cellpose dynamics iterations | blank |
| `_flow_threshold` | Flow error threshold. It only has an effect in 2D. | `0.4` |
| `_stitch_threshold` | IoU needed to link a mask to the mask in the next plane. It only has an effect in 2D. | `0.7` |

### Tiling (both segmentations)

| CSV column | Purpose | Default |
| --- | --- | --- |
| `tile_size_x`, `tile_size_y`, `tile_size_z` | Tile size in voxels of the segmented level | blank: cut to fit `max_tile_voxels` |
| `tile_overlap` | Overlap between tiles | the tile planner's |
| `halo` | Context read around each tile | the tile planner's |
| `max_tile_voxels` | Most voxels one tile may read, halo included | 300 M |

`--label_offset_step` (1000000) and `--multicut_beta` (0.5) are parameters for the whole run;
see [organoid_cyte](../organoid_cyte/README.md).

### Border objects

An object is dropped when its bounding box touches any face of the image, the first and last
z-planes included. Such an object is cut by the field of view, so its volume, shape and
intensities are wrong. `zarrsmith filter-labels` zeroes the dropped objects on every pyramid
level and renumbers the kept ones 1..N, in the labels and in the feature table. Nuclei and
cells are filtered separately. A cell is larger than its nucleus, so it touches the border
first: a kept nucleus can belong to a dropped cell.

### Features (`zarrsmith measure`)

| CSV column | Purpose | Default |
| --- | --- | --- |
| `features_channels` | Channels to measure | every channel |
| `features_extra_properties` | Extra `regionprops` shape properties | none |
| `features_extra_intensity_properties` | Extra intensity properties | none |

The labels and the image are measured at level 0 (`pixel_size`). `area` is the volume in
voxels, and the `bbox-*` and `centroid-*` columns are in voxels of level 0, in z y x order.

## Default settings

The defaults come from tests on the confocal CZI `261117_KV_8ss_28C_e1_40x_z-02__AcquisitionBlock2`
(2026-12, on ba-training):

| Test | Result |
| --- | --- |
| 2D per plane, stitched across z, at the original voxel size | Half of the objects span a single plane. |
| 2D at 0.4 µm isotropic | Nuclei up to 48 µm deep (wrongly stitched), many cell fragments |
| 3D at 0.4 µm, `cellprob_threshold -0.5` | Nuclei 96% inside a cell, 73% of cells with one nucleus, but ragged edges in dim regions |
| + `flow3D_smooth 2`, `min_size 200` | No tiny fragments. Cells with no nucleus fall from 25% to 11%. The edges of dim objects stay ragged. |
| + `cellprob_threshold -1.5` | Objects about 2% larger. Little change otherwise. |
| 0.75 µm, `min_size 30` | Smooth edges along the vesicle lining, dim nuclei less spiky, 4% of cells with no nucleus, Cellpose 5× faster. Cells with 2+ nuclei rise from 2.5% to 6%, many of them on the first z-plane. More of the GFP+ cells are found than at 0.6 µm. |
| 0.6 µm, `min_size 60`, border objects dropped | 835 nuclei and 838 cells, of which 508 and 406 are kept: about half of the dropped objects touch the first z-plane. 90% of the kept cells have one nucleus, 10% none. |
| 0.75 µm, labels at 0.5 µm, border objects dropped | 815 nuclei and 782 cells, of which about 500 and 370 are kept. Every kept cell has one nucleus or none. |
| The defaults: 0.4 µm image with 3 levels, tiled Cellpose on level 1 (0.8 µm), labels at 0.4 µm, border objects dropped | 806 nuclei and 766 cells, of which 493 and 367 are kept. 94% of the kept cells have one nucleus, 5% none, and one has two. |

Cellpose segments at 0.8 µm by default, close to the 0.75 µm that gave the best objects. Each
segmentation takes about 1.5 minutes on a V100. The SPIM data were not tested with these
settings. Check a few datasets in napari before relying on them.

## Parameters

| Parameter | Default | Purpose |
| --- | --- | --- |
| `--input_csv` | required | Input CSV |
| `--outdir` | `results` | Base directory of the outputs left blank in the CSV |
| `--cellpose_model_path` | none | Cellpose model file. Default: Cellpose-SAM, downloaded by each task. |
| `--label_offset_step` | `1000000` | Label-ID offset between tiles while stitching (one default for every workflow, in `conf/modules.config`). Must exceed the largest label Cellpose gives one tile; LOCAL_LABEL_MATCHER stops if a tile has more. The final labels are numbered 1..N, so it does not show in the output. |
| `--multicut_beta` | `0.5` | Merging of the objects cut by a tile edge |
| `--<column>` | see `nextflow.config` | Default of any setting column |

Pass `--cellpose_model_path` with a shared copy of the Cellpose-SAM weights (`cpsam`, as in
`template_run.sh`), so that each task does not download them (1.2 GB).

## Re-running

These steps skip their work when their saved output already exists, even with new settings:

- `ZARRSMITH_CONVERSION`, when the converted OME-Zarr exists (only if `output` is set).
- `RESAMPLE_IMAGE`, when the saved image exists: delete it after changing `pixel_size`,
  `num_levels` or `downscale_factor`.
- `RESAMPLE_<SEG>_LABELS`, when the `_all_` labels exist.
- `ZARRSMITH_FEATURE_EXTRACTION`, when the `_all_` feature table exists.
- `ZARRSMITH_FILTER`, when the `_filt_` labels exist.

After changing a Cellpose setting, delete the `_all_` and `_filt_` labels and tables of that
segmentation first.

## Running the workflow

```bash
module load Nextflow/25.10.1
module load Miniforge3/24.1.2-0

nextflow run /path/to/nf-modules/workflows/kv_segmentation/main.nf \
    -lib /path/to/nf-modules/lib \
    --input_csv /path/to/samplesheet.csv \
    --outdir /scratch/$USER/kv_segmentation/results \
    --cellpose_model_path /path/to/cellpose_models/cpsam \
    -resume
```

To submit a batch job instead, update the marked values in `template_run.sh`, then:

```bash
mkdir -p logs
sbatch template_run.sh
```
