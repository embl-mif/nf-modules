# gastruloid_sc

Single-cell image analysis of gastruloids imaged on the Zeiss LSM980: from the CZI file to per-cell
populations and tissue shape, every image kept as OME-Zarr. Each row of the input CSV is one
gastruloid (one scene of a CZI file); all rows run in parallel. A port of the
`gastruloid-sc-image-analysis` scripts (0-6) to nf-modules.

## Steps

| # | Step | Module | Original script |
| --- | --- | --- | --- |
| 1 | Convert one CZI scene to OME-Zarr | `ZARRSMITH_CONVERSION` | `0_save_czi_as_indiv_tifs.ijm` |
| 2 | Correct the chromatic shift between channels along z (optional) | `ZARRSMITH_CHROMATIC_SHIFT` | `1_vox_iso_...` (per-channel z crop) |
| 3 | Resample to isotropic voxels (0.7 µm) | `ZARRSMITH_RESAMPLE` | `1_vox_iso_...` |
| 4 | Tissue mask from DAPI | `TAPENADE_MASK` | `2_mask_contrastenhancement_...` |
| 5 | Local contrast enhancement of DAPI in the mask, as a new channel `DAPI_enhanced` | `TAPENADE_LOCAL_CONTRAST` | `2_mask_contrastenhancement_...` |
| 6 | 3D Cellpose-SAM nuclei segmentation of `DAPI_enhanced`, tile by tile, merged | `TILED_CELLPOSE_SAM_ZARR` | (Cellpose script, not in the repository) |
| 7 | Correct the intensity loss with depth against DAPI (NaN outside the mask), plus `C1_blurred` | `TAPENADE_INTENSITY_NORMALIZE` | `4_intensity_correction_batch.py`, blur of `5_...` |
| 8 | Measure every nucleus against the corrected image | `ZARRSMITH_FEATURE_EXTRACTION` | `5_intensity_quantification_...` |
| 9 | Keep the nuclei of at least 600 voxels, renumbered | `ZARRSMITH_FILTER` | `5_intensity_quantification_...` |
| 10 | Classify the nuclei into populations (C1 multi-Otsu, C2 triangle), paint the populations | `POPULATION_CLASSIFY` | `5_intensity_quantification_...` |
| 11 | Shape of the tissue mask (medial sheet) | `MEDIAL_SHEET_SHAPE` | `6_shape_analysis_medial_sheet.py` |
| 12 | Merge the per-sample population summaries and shape measurements | in the workflow | the global CSVs of `5_` and `6_` |

Steps 4 to 7 and 10 run in conda environments (tapenade has no image); the others in the
ZarrSmith and Cellpose images. Cellpose runs on GPUs.

```
CZI scene -> 1 convert -> 2 chromatic shift -> 3 resample ─┬─> 4 mask ─┬─> 5 contrast -> 6 Cellpose ─┐
                                                           │           ├─> 11 shape ───────────────────┼─> 12 merge
                                                           └───────────┴─> 7 correction <──────────────┤
                                                                            └─> 8 features -> 9 filter -> 10 populations
```

## Running

1. Copy `template_samplesheet.csv` and fill one row per gastruloid (see [Input CSV](#input-csv)).
   It has a column for the output of every step, left empty, and the main settings of every step,
   filled with the values of the original analysis. Fill the output columns you want to keep with
   absolute paths, and remove or empty any setting column to fall back to its default.
2. Copy `template_run.sh` to your run directory, edit the lines marked `# <--- MODIFY` (e-mail,
   paths to `main.nf`, `lib/`, the work directory, the CSV, the directory of the merged tables and
   the Cellpose model). The script loads `Nextflow` and `Miniforge3`: Miniforge is needed for the conda
   environments of the tapenade modules and of the conversion.
3. Submit it: `mkdir -p logs && sbatch template_run.sh`.

Re-submit the same script to resume after a failure (`-resume`, same `-work-dir`).

The first run builds two conda environments (tapenade, and ZarrSmith with the microscope readers)
in `/g/mif-hd/shared/conda_envs`, which takes a while; later runs reuse them.

## How settings are resolved

Every CSV column below also exists as a workflow parameter of the same name (set in
`nextflow.config`, or on the command line with `--<column> <value>`, e.g. `--filter_min_area 800`).
For each row, a setting is taken from:

1. the row's cell, when it is not blank;
2. else the parameter (the defaults below are those of `nextflow.config`, the settings of the
   original analysis);
3. else, for a parameter left at `null`, the module's own default.

Right before each step, the workflow builds the step's settings from the row this way and passes
**only** those to the module. Changing a column of one step therefore only re-runs that step and
the steps after it.

Lists in a cell are separated by `;` (`647;555;488;405`). Channels are given by **name** (the
channel names of the image, set at conversion with `channel_names`) or by 0-based index.

## Input CSV

One row per gastruloid. Only `input` is required. Every output column takes an **absolute** path
(a relative path is refused), or is left blank: the output is then written in the work directory
of its task, under the name given as default below. Outputs in the work directory are passed on to
the next steps, but are **lost when the work directory is cleaned**: give an absolute path to
every output you want to keep (at least `populations_output`, `populations_summary_output` and
`medial_sheet_output`, and the label images you want to look at).

### General

| Column | Default | Description |
| --- | --- | --- |
| `input` | required | The microscopy file, e.g. the `.czi` of the plate. |
| `dataset_id` | `<input basename>_<row number>` | Name of the sample in task names, output file names and the merged tables. Keep it unique. |

### 1. Conversion (`zarrsmith convert`)

The converted OME-Zarr is skipped if it already exists (complete) at `output`.

| Column | Default | Description |
| --- | --- | --- |
| `output` | `<dataset_id>.ome.zarr` in the work dir | Converted OME-Zarr. |
| `microscope` | `zeiss` | Reader: `zeiss`, `luxendo`, `opera`, `viventis`, `scape`, `evident`, `zarr`, ... |
| `scene_index` | first scene | Scene of the CZI file to convert (0-based): one row per scene. |
| `channel_names` | from the file | Channel names, space-separated, in channel order (`AF647 AF568 AF488 DAPI`). **Set them**: every later step finds its channels by name, and the LSM980 CZI files name them `AF647-T1`, `AF568-T2`, `AF488-T3`, `DAPI-T4`, so the default `DAPI` would not be found. Use the same names in the channel settings (`normalize_smooth_channels`, `classify_channels`, `normalize_wavelengths` pairs). |
| `channel_colors` | from the file | Channel colours (hex or matplotlib names), space-separated. |
| `chunk_size` | ZarrSmith | Chunk shape, in the order of the axes present (e.g. `1 64 256 256`). |
| `max_size(MB)` | ZarrSmith | Largest chunk in MB, when `chunk_size` is not set (CSV column only). |
| `zarr_format` | ZarrSmith (3) | `3` (NGFF 0.5) or `2` (NGFF 0.4). |
| `num_levels` | ZarrSmith | Number of pyramid levels. |
| `downscale_factor` | ZarrSmith | Factor between pyramid levels: one value, or `z y x`. |
| `subset` | whole image | Crop before conversion, e.g. `z=10:120;y=0:2048`. |
| `shards` | `auto` | Shard shape, `auto`, or `none` (zarr v3). |
| `shard_target_mb` | ZarrSmith | Target shard size with `shards auto`. |
| `shard_exclude_axes` | `t c` | Axes never merged into a shard; `none` lets every axis merge. |
| `num_workers` | ZarrSmith | Writer threads (also used by the chromatic shift). |
| `drop_singleton` | `false` | Drop singleton `t`/`c`/`z` axes. Keep `false`. |

### 2. Chromatic shift (`zarrsmith chromatic-shift`, optional)

Replaces the per-channel z crop of the original analysis (C1 and C2 lost their first 2 slices,
C3 one at each end, DAPI its last 2): a crop by different amounts per channel is a shift of
the channels against each other along z. ZarrSmith measures it on the sample, or applies fixed
shifts. Skipped if `chromatic_output` already exists.

| Column | Default | Description |
| --- | --- | --- |
| `chromatic_shift` | `false` | `true` to run this step; otherwise the converted image goes on as it is. |
| `chromatic_reference_channel` | `DAPI` | Channel that keeps its position (shift 0). |
| `chromatic_shifts` | measured | Fixed shifts instead of the estimate: one per channel, in µm, in channel order, positive towards higher z (space or `;` separated). The original crop corresponds to `-4 -4 -2 0` at 2 µm z steps (**check the sign on one sample** before relying on it). |
| `chromatic_max_shift` | 10% of the depth | Largest shift searched, in µm. |
| `chromatic_extent` | `intersection` | `intersection` crops to the planes every channel covers (as the original crop), `union` grows z so no channel loses data, `same` keeps the size. |
| `chromatic_order` | `1` | `1` interpolates linearly; `0` rounds the shifts to whole planes. |
| `chromatic_timepoint` | `0` | Timepoint the shift is measured on. |
| `chromatic_fail_on_warning` | `false` | `true` to fail the sample when the estimate has warnings. |
| `chromatic_output` | `<dataset_id>_csc.ome.zarr` in the work dir | Corrected OME-Zarr. |
| `chromatic_report` | `<dataset_id>_chromatic_shift.json` in the work dir | Estimate report (the shifts used). |

### 3. Resampling (`zarrsmith resample`)

Skipped if `resampled_output` already exists.

| Column | Default | Description |
| --- | --- | --- |
| `pixel_size` | `0.7` | New voxel size in µm: one value (isotropic) or `z y x`. `none` skips the step. All pixel-based settings below (sigmas, box size, erosion, 600 voxels) refer to this voxel size. |
| `resample_fast` | `false` | `true` reads a coarser pyramid level when shrinking (faster, keeps its aliasing). |
| `resampled_output` | `<dataset_id>_resampled.ome.zarr` in the work dir | Resampled OME-Zarr: the image of every later step. |

### 4. Tissue mask (`TAPENADE_MASK`, tapenade `compute_mask`)

| Column | Default | Description |
| --- | --- | --- |
| `mask_channel` | `DAPI` | Channel the mask is computed from. |
| `mask_resolution_level` | `0` | Pyramid level the mask is computed at (the other levels are resized). |
| `mask_method` | `snp otsu` | `snp otsu` (signal-noise product), `otsu`, or `threshold` (fixed value). |
| `mask_sigma_blur` | `3` | Gaussian blur, in voxels (about 1/3 of the typical object size). |
| `mask_threshold_factor` | `0.8` | Factor on the Otsu threshold. |
| `mask_threshold_value` | `0.5` | Threshold of `mask_method threshold`. |
| `mask_post_processing` | `none` | `none`, `fill_holes`, or `convex_hull`. |
| `mask_keep_largest_cc` | `true` | Keep only the largest connected component. |
| `mask_registered_image` | `false` | `snp otsu` only: ignore zero voxels (padding). |
| `mask_n_erosion_steps` | `2` | Erosion iterations after post-processing. |
| `mask_output` | `<dataset_id>_mask.ome.zarr` in the work dir | Mask label OME-Zarr (1 = tissue). |

### 5. Local contrast (`TAPENADE_LOCAL_CONTRAST`, tapenade `local_contrast_enhancement`)

Writes a copy of the image with one more channel, `<contrast_channel><contrast_suffix>`
(`DAPI_enhanced`): the channel's local percentiles mapped to 0..1 inside the mask, 0 outside
(stored in the image's data type, scaled to its range).

| Column | Default | Description |
| --- | --- | --- |
| `contrast_channel` | `DAPI` | Channel to enhance. |
| `contrast_resolution_level` | `0` | Pyramid level the enhancement is computed at. |
| `contrast_box_size` | `10` | Half-size of the local boxes, in voxels (boxes of 2 x 10 + 1). |
| `contrast_perc_low` | `1` | Percentile mapped to 0. |
| `contrast_perc_high` | `99` | Percentile mapped to 1. |
| `contrast_suffix` | `_enhanced` | Suffix of the new channel's name. |
| `enhanced_output` | `<dataset_id>_enhanced.ome.zarr` in the work dir | Image with the enhanced channel. |

### 6. Tiled Cellpose-SAM (`TILED_CELLPOSE_SAM_ZARR`)

The enhanced image is cut into tiles (one tile if it fits the budget), each tile is segmented
on a GPU, and the tiles are merged into one label image: ZarrSmith allocates it, writes level 0 in
one or more jobs (`--fuse_shares`), then builds its pyramid. A time-lapse is segmented, matched and
fused in batches of `--timepoints_per_job` timepoints, its nuclei merged across tiles within each
timepoint. The label image is written to `labels_output`, or `<outdir>/masks/<sample>_merged_labels.ome.zarr`
(an absolute path every job writes to).

| Column | Default | Description |
| --- | --- | --- |
| `cellpose_channels` | `<contrast_channel><contrast_suffix>` (`DAPI_enhanced`) | Channel(s) to segment, by name or index. |
| `resolution_level` | `0` | Pyramid level segmented. |
| `cellpose_do_3D` | `true` | 3D segmentation (the voxels are isotropic after resampling, so no anisotropy is applied). |
| `cellpose_diameter` | Cellpose-SAM default | Nucleus diameter, in voxels. |
| `cellpose_cellprob_threshold` | `5` | Cell probability threshold (higher: fewer, more confident nuclei). |
| `cellpose_flow_threshold` | `0.4` | Flow error threshold. |
| `cellpose_flow3D_smooth` | `1` | Sigma of the smoothing of the 3D flows. |
| `cellpose_niter` | Cellpose default | Mask reconstruction iterations. |
| `cellpose_halo` | `20` | Context read around each tile, in voxels. |
| `tile_size_x`, `tile_size_y`, `tile_size_z` | cut to fit `max_tile_voxels` | Tile size per axis. |
| `tile_overlap` | `0` | Overlap between neighbouring tiles. |
| `max_tile_voxels` | 300000000 | Most voxels one tile may read, halo included. |
| `use_physical_units` | `false` | Tile sizes, overlap and halo in µm instead of voxels. |
| `labels_output` | `<dataset_id>_merged_labels.ome.zarr` in the work dir | Nuclei label OME-Zarr (uint32). |

### 7. Intensity correction (`TAPENADE_INTENSITY_NORMALIZE`, tapenade `normalize_intensity`)

Divides each channel by the DAPI reference smoothed over the nuclei inside the mask (raised to a
per-wavelength power), and rescales it around the brightest plane. The output is float32 and
**NaN outside the mask**: a nucleus reaching outside the mask gets a NaN mean and is left out of
the populations, as in the original analysis.

| Column | Default | Description |
| --- | --- | --- |
| `normalize_reference_channel` | `DAPI` | Reference channel. |
| `normalize_channels` | every channel | Channels to correct and write (the reference is corrected too, as a check). |
| `normalize_wavelengths` | `647;555;488;405` | Excitation wavelength of each channel, in channel order (C1 647, C2 555, C3 488, DAPI 405), or `channel=wavelength` pairs. Only 405, 488, 555 and 647 are known. |
| `normalize_resolution_level` | `0` | Pyramid level the correction is computed at. |
| `normalize_sigma` | `20` | Smoothing of the reference, in voxels. |
| `normalize_width` | `3` | Planes around the brightest plane used to rescale. |
| `normalize_use_labels` | `true` | Average the reference over the nuclei (`false`: over the whole mask). |
| `normalize_smooth_channels` | `C1` | Corrected channels also written smoothed, as `<channel><normalize_smooth_suffix>` (`C1_blurred`). `none` in a cell (or `--normalize_smooth_channels none`) for no smoothed channel; then classify `C1` instead of `C1_blurred`. |
| `normalize_smooth_sigma` | `1` | Masked Gaussian of the smoothed channels, in voxels: one value for all of them, or one per channel, in the order of `normalize_smooth_channels` (`C1;C2` with `1;2`). Any other number of values is an error. |
| `normalize_smooth_suffix` | `_blurred` | Suffix of the smoothed channels' names. |
| `normalized_output` | `<dataset_id>_normalized.ome.zarr` in the work dir | Corrected OME-Zarr (`C1, C2, C3, DAPI, C1_blurred`). |

### 8. Features (`zarrsmith measure`)

Shape (area in voxels, centroid, bounding box, solidity, extent) and mean, min and max intensity
of every channel (`mean_intensity_ch<i>_<name>`), per nucleus. Skipped if `features_output`
already exists.

| Column | Default | Description |
| --- | --- | --- |
| `features_channels` | every channel | Channels measured. Keep the channels used by `classify_channels`. |
| `features_extra_properties` | none | Extra `regionprops` shape properties, e.g. `euler_number`. |
| `features_extra_intensity_properties` | none | Extra `regionprops` intensity properties. |
| `features_output` | `<dataset_id>_features.csv` in the work dir | Features of every nucleus. |

### 9. Size filter (`zarrsmith filter-labels`)

Skipped if `filtered_labels_output` already exists.

| Column | Default | Description |
| --- | --- | --- |
| `filter_min_area` | `600` | Smallest nucleus kept, in voxels (600 voxels of 0.7 µm = 206 µm³). |
| `filter_max_area` | none | Largest nucleus kept, in voxels. |
| `filter_properties` | none | Limits on other columns, e.g. `solidity>0.8`. |
| `filtered_labels_output` | `<dataset_id>_filtered_labels.ome.zarr` in the work dir | Kept nuclei, renumbered 1..N. |
| `filtered_features_output` | `<dataset_id>_filtered_labels.csv` in the work dir | Their features, with `original_label`. |

### 10. Populations (`POPULATION_CLASSIFY`)

Per sample: drop nuclei with a NaN mean, scale each channel's means from their minimum to their
99.99th percentile, and threshold the raw means.

| Column | Default | Description |
| --- | --- | --- |
| `classify_channels` | `C1_blurred;C2` | Channels classified (their `mean_intensity` column). |
| `classify_methods` | `multiotsu;triangle` | Method per channel: `multiotsu`, `otsu`, `triangle`, `yen`, `li`. |
| `classify_classes` | `3` | Classes of `multiotsu`. |
| `classify_percentile_high` | `99.99` | Percentile mapped to 1 by the scaling. |
| `populations_output` | `<dataset_id>_populations.csv` in the work dir | Per-nucleus table: features, `volume_um3`, `scaled_<channel>`, `population_<channel>`. |
| `populations_summary_output` | `<dataset_id>_populations_summary.csv` in the work dir | One-row summary: counts, thresholds, means, class proportions. |
| `populations_settings_output` | `<dataset_id>_populations_settings.json` in the work dir | Settings and values used. |
| `populations_dir` | the work dir | Population label images, `<dataset_id>_population_<channel>.ome.zarr` (class + 1 per nucleus). |

### 11. Medial-sheet shape (`MEDIAL_SHEET_SHAPE`)

PCA of the tissue mask, quadratic medial surface, projected and curved area, curved axis lengths,
height, bending and aspect ratios, volume and flat-sheet thickness.

| Column | Default | Description |
| --- | --- | --- |
| `medial_resolution_level` | `0` | Pyramid level of the mask. On level 1, halve `medial_smooth_sigma`. |
| `medial_smooth` | `true` | Smooth the mask first. |
| `medial_smooth_sigma` | `8` | Smoothing sigma, in voxels of the level. |
| `medial_smooth_threshold` | `0.4` | Threshold of the smoothed mask. |
| `medial_half_thickness` | `1.4` | Half-thickness of the medial band, in µm. |
| `medial_grid_resolution` | `0.7` | PC1-PC2 grid resolution, in µm. |
| `medial_pc3_line_step` | `0.7` | Sampling step of the height along PC3, in µm. |
| `medial_footprint_closing_size` | `3` | Binary closing of the footprint (`1`: none). |
| `medial_fill_footprint_holes` | `true` | Fill the holes of the footprint. |
| `medial_sheet_output` | `<dataset_id>_medial_sheet.csv` in the work dir | Measurements (one row). |

## Workflow parameters

Set on the command line (`--<name>`) or in `nextflow.config`; they apply to the whole run.

| Parameter | Default | Description |
| --- | --- | --- |
| `--input_csv` | required | The input CSV. |
| `--outdir` | `results` (launch directory) | Directory of the merged tables (the per-sample outputs go to their CSV column, or to the work directory). |
| `--cellpose_model_path` | Cellpose-SAM built-in | Cellpose model; the template uses `/g/mif-hd/shared/cellpose_models/cpsam`. |
| `--label_offset_step` | `1000000` | Label-ID offset between tiles while stitching (one default for every workflow, in `conf/modules.config`). Must exceed the largest label Cellpose gives one tile; LOCAL_LABEL_MATCHER stops if a tile has more. The final labels are numbered 1..N, so it does not show in the output. |
| `--multicut_beta` | `0.5` | Edge-cut trade-off of the label solver that merges nuclei split between tiles. |
| `--timepoints_per_job` | `5` | Time-lapses: timepoints segmented by one Cellpose job (per tile) and fused by one ZarrSmith job. Images with one timepoint are one job per tile, as before. |
| `--fuse_shares` | `1` | Jobs that fuse the label tiles of one image (or batch of timepoints), each writing a share of level 0. |
| `--merged_populations_summary` | `<outdir>/populations_summary_all_samples.csv` | Population summaries of all samples. |
| `--merged_medial_sheet` | `<outdir>/medial_sheet_all_samples.csv` | Medial-sheet measurements of all samples. |
| `--max_memory`, `--max_cpus`, `--max_time` | `512.GB`, `48`, `14.d` | Caps on the resources of one task. |

## Outputs

Per sample, each step writes to its output column, or, when the column is blank, to its task's work
directory under these names:

| Step | Outputs |
| --- | --- |
| 1. Conversion | `<id>.ome.zarr` |
| 2. Chromatic shift | `<id>_csc.ome.zarr`, `<id>_chromatic_shift.json` |
| 3. Resampling | `<id>_resampled.ome.zarr` |
| 4. Tissue mask | `<id>_mask.ome.zarr` |
| 5. Local contrast | `<id>_enhanced.ome.zarr` |
| 6. Cellpose | `<id>_merged_labels.ome.zarr` |
| 7. Intensity correction | `<id>_normalized.ome.zarr` |
| 8. Features | `<id>_features.csv` |
| 9. Size filter | `<id>_filtered_labels.ome.zarr`, `<id>_filtered_labels.csv` |
| 10. Populations | `<id>_populations.csv`, `<id>_populations_summary.csv`, `<id>_populations_settings.json`, `<id>_population_C1_blurred.ome.zarr`, `<id>_population_C2.ome.zarr` |
| 11. Shape | `<id>_medial_sheet.csv` |

At the end of the run, under `--outdir`:

```
<outdir>/
├── populations_summary_all_samples.csv
└── medial_sheet_all_samples.csv
```

The two tables are merged from the per-sample files: one row per sample (per timepoint for the
shape), every column of any sample kept, sorted by `dataset_id`.

## Re-running

- Conversion, chromatic shift, resampling, feature extraction and the size filter **skip** a
  step whose output already exists at its absolute path (output column set), even if its
  settings changed: delete the output (and the outputs after it) to recompute it. Outputs left in
  the work directory are new for every task, so they are always recomputed when the task runs.
- The mask, local contrast, intensity correction, Cellpose merge, populations and shape rewrite
  their outputs when they run.
- With `-resume`, a step only runs again when its own settings or inputs changed.

## Differences from the original scripts

- Every image is OME-Zarr; no TIFF is written. Voxel sizes come from the image metadata instead of
  being typed in the scripts.
- The per-channel z crop is replaced by a chromatic shift correction (step 2), measured or fixed.
- The population masks are label OME-Zarrs with the full pyramid.
- Every class gets a proportion column, also when no nucleus falls in it.
- A sample with fewer than 3 nuclei, or that cannot be thresholded, is kept in the summary with
  its `status` instead of being skipped; a shape analysis that fails gives a `failed` row.
