# CELLPOSE_SAM

Cellpose-SAM for OME-Zarr images only: it reads an OME-Zarr image (local, or remote at `https://`, `s3://`, `gs://`) and writes OME-Zarr labels. Convert other formats first (e.g. with CONVERSION, or PREPARE_IMAGES, which converts only what is not a usable OME-Zarr).

Uses the [ZarrSmith](https://github.com/embl-mif/zarrsmith) library: its Python API (in `resources/usr/bin/cellpose_sam_zarr.py`).

Segments an OME-Zarr image, or one region of it (an ROI or a tile, plus a halo), with Cellpose-SAM (GPU) and writes the instance labels as an OME-Zarr label image. Retries on GPU out-of-memory / init failures (up to 2 times).

Reading and writing go through ZarrSmith. The module runs in the conda environment of `environment.yml` (Cellpose 4.1.1, PyTorch 2.8 for CUDA 12.8, ZarrSmith at a pinned commit; the same packages as `containers/cellpose_zarr`):

- **Input:** NGFF 0.4, 0.5 or 0.6, at `resolution_level`. The region is read with its halo (`ZarrManager.read_region`), Cellpose segments the block with the halo, and only the region itself is kept. The halo is only used with an ROI or tile bounds.
- **Output:** uint32 labels marked as label data, with the voxel size and units of the segmented level and the translation of the region's first voxel, so the store sits where the region is in the image. NGFF 0.4 inputs give 0.4 / zarr v2, 0.5 and 0.6 inputs give 0.5 / zarr v3.
- **Pyramid:** untiled outputs follow the source image from `resolution_level` on (same number of levels below it, same factors), sampled with `nearest` so ids are never mixed. Tiles (`meta.is_tiled`) are written at level 0 only, since they are only read there before they are fused.
- **Physical units:** with `use_physical_units`, ROI bounds and halo are converted by ZarrSmith with the NGFF 0.6 convention (the translation is the centre of the first voxel); a bound past the image edge is refused.

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map (`id`, plus Cellpose options such as `segmentation_channels`, `diameter`, `flow_threshold`, `cellprob_threshold`, `do_3D`, `flow3D_smooth` (sigma of the 3D flow smoothing, with `do_3D`), `halo`, `resolution_level`, the ROI `x_min` ... `z_max`, `is_tiled`, `timepoints`: the timepoints to segment, e.g. `"0 1 2"`, written along `t` of the output, one at a time; default every timepoint. Without `segmentation_channels`, the first 3 channels, the most Cellpose-SAM uses) |
| `local_image` | path | Local OME-Zarr to segment |
| `image_uri` | val | Image given as a value instead of `local_image`: a local path, or a remote OME-Zarr (`https://`, `s3://`, `gs://`; ZarrSmith after 0.7.0), read in place with `params.storage_options` |
| `pretrained_cellpose_model` | path | Optional custom Cellpose model file |

## Output
| Name | Type | Description |
| --- | --- | --- |
| `labels` | `tuple(meta, zarr)` | Label OME-Zarr (`meta.zarr_output`, default `<id>_labels.ome.zarr`) |
