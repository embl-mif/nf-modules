# CELLPOSE_SAM_TWO_PASS

Segments images in two passes with Cellpose-SAM. A seed segmentation is measured and its
objects filtered by size and shape. The segmented channel is then zeroed outside the kept
objects (added to the image as `<channel>_clean`), and the cleaned image is segmented again.
Both passes are [CELLPOSE_SAM_SEGMENTATION](../cellpose_sam_segmentation/README.md): an image
that fits one tile (`max_tile_voxels`) is one Cellpose job, a larger one is tiled and merged.
Used by [conv_mip_cpsam_filt_mask_cpsam](../../../workflows/conv_mip_cpsam_filt_mask_cpsam/README.md)
and [endo_morph](../../../workflows/endo_morph/README.md), on 2D maximum-intensity projections.

## Steps

| Step | Runs | Does |
| --- | --- | --- |
| `SEED` (`CELLPOSE_SAM_SEGMENTATION`) | per image | Segments `seed_channels` at level 0 into the seed labels. |
| `FEATURE_EXTRACTION` | per image | `zarrsmith measure`: the seed objects against the image. |
| `FILTER` | per image | `zarrsmith filter-labels`: keeps the objects within the area and property limits, renumbered 1..N. |
| `CLEAN_CHANNEL` | per image | `zarrsmith mask`: every channel, plus `clean_channel` zeroed outside the kept objects. |
| `FINAL` (`CELLPOSE_SAM_SEGMENTATION`) | per image | Segments the cleaned image (`cellpose_channels`) into the final labels. |

## Take

| Name | Type | Description |
| --- | --- | --- |
| `ch_images` | `tuple(meta, image)` | The image: a local OME-Zarr (path). `meta` holds the CSV row's columns below and the output paths. |
| `val_label_offset_step` | val | Label-id offset between tiles (tiled images). |
| `val_multicut_beta` | val | `LABEL_SOLVER` edge-cut trade-off (tiled images). |

### `meta` keys

| Key | Default | Description |
| --- | --- | --- |
| `id` | required | Image name, used in task names. |
| `seed_channels` | required | Channels of the seed pass. |
| `seed_diameter`, `seed_niter`, `seed_flow_threshold`, `seed_cellprob_threshold`, `seed_halo`, `seed_do_3D`, `seed_flow3D_smooth`, `seed_use_physical_units` | Cellpose defaults; `seed_halo` 20 | Seed pass settings. |
| `cellpose_channels`, `cellpose_diameter`, `cellpose_niter`, `cellpose_flow_threshold`, `cellpose_cellprob_threshold`, `cellpose_halo`, `cellpose_flow3D_smooth`, `do_3D`, `use_physical_units`, `resolution_level` | Cellpose defaults; `cellpose_halo` 20; level 0 | Final pass settings. |
| `x_min` … `z_max` | whole image | Region of interest of both passes. |
| `features_resolution_level`, `features_channels`, `features_extra_properties`, `features_extra_intensity_properties`, `features_intensity_percentiles` | level 0, every channel | Measurement of the seed objects. |
| `filter_min_area`, `filter_max_area`, `filter_properties` | none | Filter limits. |
| `clean_channel` | the first seed channel | Channel to clean. |
| `seed_output`, `labels_output` | `<work dir>/cellpose_sam_two_pass/<id>_seed_labels.ome.zarr`, `..._labels.ome.zarr` | Label images: absolute, on a filesystem every job sees. |
| `features_output`, `filter_output`, `filter_csv_output`, `clean_output` | the task's work directory | Other outputs (absolute). |

Each Cellpose setting without a value takes the parameter of the same name (`--seed_diameter`,
`--cellpose_diameter`, ...) when it is set (`Utils.cellposeSettings`). The run's parameters
`--cellpose_model_path`, `--max_tile_voxels` and `--storage_options` are read too.

## Emit

| Name | Type | Description |
| --- | --- | --- |
| `seed_labels` | `tuple(meta, path)` | The seed label image. |
| `features` | `tuple(meta, path)` | Measurements of the seed objects. |
| `filtered` | `tuple(meta, path, path)` | The kept seed labels and their measurements. |
| `clean` | `tuple(meta, path)` | The cleaned image. |
| `labels` | `tuple(meta, path)` | The final label image. |
| `versions` | path | `versions.yml` of the ZarrSmith steps. |
