# bianchi

Two Cellpose-SAM segmentations of each dataset, one per stain: **nuclei** from DAPI and
**cells** from phalloidin. The features of both label images are then measured against the
image. Each row of the input CSV is one dataset, and all rows run in parallel. Every input is
first converted to OME-Zarr with ZarrSmith: a Zeiss CZI, or an OME-Zarr such as the light-sheet
(SPIM) exports. ZarrSmith picks the reader from the input. The image is then resampled to an
isotropic voxel size (0.75 micrometer by default), and both segmentations and the features use
the resampled image. By default Cellpose segments in 3D. The defaults are the best settings
found on the confocal CZI; see [Default settings](#default-settings).

## Steps

| # | Step | Module |
| --- | --- | --- |
| 1 | Convert the input to OME-Zarr | `ZARRSMITH_CONVERSION` |
| 2 | Resample to an isotropic voxel size | `ZARRSMITH_RESAMPLE` |
| 3a | Cellpose-SAM on the nuclei channel (DAPI) | `CELLPOSE_SAM_ZARR_MIF` as `CELLPOSE_NUCLEI` |
| 3b | Cellpose-SAM on the cells channel (phalloidin) | `CELLPOSE_SAM_ZARR_MIF` as `CELLPOSE_CELLS` |
| 4a | Measure every nucleus against every channel | `ZARRSMITH_FEATURE_EXTRACTION` as `FEATURES_NUCLEI` |
| 4b | Measure every cell against every channel | `ZARRSMITH_FEATURE_EXTRACTION` as `FEATURES_CELLS` |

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
| `resampled_output` | The resampled OME-Zarr, which is segmented and measured | `<outdir>/resampled/<dataset_id>_resampled.ome.zarr` |
| `nuclei_labels_output` | Nuclei labels (OME-Zarr) | `<outdir>/labels/<dataset_id>_nuclei.ome.zarr` |
| `cells_labels_output` | Cell labels (OME-Zarr) | `<outdir>/labels/<dataset_id>_cells.ome.zarr` |
| `nuclei_features_output` | Nuclei feature table | `<outdir>/measurements/<dataset_id>_nuclei_features.csv` |
| `cells_features_output` | Cell feature table | `<outdir>/measurements/<dataset_id>_cells_features.csv` |

An output path given in the CSV must be absolute.

### Conversion (`zarrsmith convert`)

The conversion columns are `microscope`, `scene_index`, `channel_names`, `channel_colors`,
`chunk_size`, `max_size(MB)`, `zarr_format`, `num_levels`, `downscale_factor`, `subset`,
`shards`, `shard_target_mb`, `shard_exclude_axes`, `num_workers` and `drop_singleton`. They work
as in [conv_cellpose](../conv_cellpose/README.md), with two differences in this workflow:

- `drop_singleton` defaults to `true`, so both kinds of input become `c z y x`.
- `microscope` can stay blank, because ZarrSmith detects the reader: `zeiss` for `.czi`, `zarr`
  for an OME-Zarr.

### Resampling (`zarrsmith resample`)

| CSV column | Purpose | Default |
| --- | --- | --- |
| `pixel_size` | Voxel size to resample to, in the units of the dataset (micrometer): one value for all three axes, or three in Z Y X order (`1 0.4 0.4`) | `0.75` |

Images are interpolated linearly, with anti-aliasing on the axes that shrink. The Cellpose
`_diameter` and `_min_size` are in pixels of the resampled image: after changing `pixel_size`,
scale `_min_size` by the cube of the ratio (30 voxels at 0.75 µm is about 200 at 0.4 µm).

### Cellpose (`nuclei_*` and `cells_*`)

The same columns exist for both segmentations. Each one starts with `nuclei_` or `cells_`.

| Column suffix | Purpose | Default nuclei / cells |
| --- | --- | --- |
| `_channels` | Channel index to segment, counted from 0. Several channels (`1;0`) give Cellpose a multi-channel input. | `0` / `1` |
| `_resolution_level` | Pyramid level to segment | `0` |
| `_do_3D` | `true`: 3D Cellpose flows. `false`: each plane in 2D, stitched across z. | `true` |
| `_diameter` | Object diameter in pixels at that level. Blank: the Cellpose-SAM default. | blank |
| `_flow_threshold` | Flow error threshold. It only has an effect in 2D. | `0.4` |
| `_cellprob_threshold` | Cell probability threshold | `-1.5` |
| `_stitch_threshold` | IoU needed to link a mask to the mask in the next plane. It only has an effect in 2D. | `0.7` |
| `_min_size` | Smallest mask kept, in voxels | `30` |
| `_niter` | Number of Cellpose dynamics iterations | blank |
| `_flow3D_smooth` | Sigma of the smoothing of the 3D flows. It only has an effect with `_do_3D`. | `2` |

The whole image is segmented in a single task, without tiling. That is fine for the 40x CZIs
(84 × 1024 × 1024) and the SPIM crops.

### Default settings

The defaults come from tests on the confocal CZI `261117_KV_8ss_28C_e1_40x_z-02__AcquisitionBlock2`
(2026-12). Compared with 0.4 µm voxels and 3D Cellpose at `cellprob_threshold -0.5`:

- **0.75 µm voxels:** the anti-aliased resampling averages out the noise in dim regions. The
  ragged slivers along the vesicle lining disappear, and dim nuclei are less spiky. Cellpose
  is about 5× faster.
- **`flow3D_smooth 2`:** fewer cell fragments. The cells with no nucleus went from 25% to 4%,
  together with the coarser voxels.
- **`min_size 30`:** removes the tiny fragments.

On that dataset, 90% of cells have exactly one nucleus. 6% have two or more: some are real
multinucleated cells, and some may be merged neighbours. The SPIM data were not tested with
these settings. Check a few datasets in napari before relying on them.

### Features (`zarrsmith measure`)

| CSV column | Purpose | Default |
| --- | --- | --- |
| `features_channels` | Channels to measure | every channel |
| `features_extra_properties` | Extra `regionprops` shape properties | none |
| `features_extra_intensity_properties` | Extra intensity properties | none |

Each label image is measured against the image level it was segmented at.

## Parameters

| Parameter | Default | Purpose |
| --- | --- | --- |
| `--input_csv` | required | Input CSV |
| `--outdir` | `results` | Base directory of the outputs left blank in the CSV |
| `--cellpose_model_path` | none | Custom Cellpose model. Default: Cellpose-SAM. |
| `--<column>` | see `nextflow.config` | Default of any setting column |

## Re-running

Three steps skip their work when the output already exists, even with new settings:

- `ZARRSMITH_CONVERSION` skips when the converted OME-Zarr exists.
- `ZARRSMITH_RESAMPLE` skips when the resampled OME-Zarr exists: delete it after changing
  `pixel_size`.
- `ZARRSMITH_FEATURE_EXTRACTION` skips when the CSV exists.

To redo one of these steps, delete its output first. Cellpose overwrites its labels every time
it runs.

## Running the workflow

```bash
module load Nextflow/25.10.1
module load Miniforge3/24.1.2-0

nextflow run /path/to/nf-modules/workflows/bianchi/main.nf \
    -lib /path/to/nf-modules/lib \
    --input_csv /path/to/samplesheet.csv \
    --outdir /scratch/$USER/bianchi/results \
    -resume
```

To submit a batch job instead, update the marked values in `template_run.sh`, then:

```bash
mkdir -p logs
sbatch template_run.sh
```
