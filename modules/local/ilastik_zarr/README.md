# ILASTIK_ZARR

Uses the [ZarrSmith](https://github.com/embl-mif/zarrsmith) library: its Python API (in `resources/usr/bin/ilastik_zarr.py`).

Runs an ilastik pixel-classification project on one tile of an OME-Zarr image, for every timepoint of a range, and writes the probabilities into an existing probability store (made by `ALLOCATE`; `PYRAMID` then builds its pyramid).

It runs in `ghcr.io/embl-mif/ilastik_zarrsmith` (`containers/ilastik_zarrsmith`: ilastik 1.4.2 and ZarrSmith 0.7.1; the image is set in `conf/modules.config`):

- `ilastik_zarr.py` (ZarrSmith) reads the classes and features of the project (h5py) and the tile of each timepoint with a margin around it (`read_region`), so the input can be any OME-Zarr: NGFF 0.4 or 0.5, zarr v2 or v3, sharded or not.
- `ilastik_bridge.py`, run by ilastik's own Python, classifies them, with ilastik started once for the whole task. It never touches Zarr: the tiles go through `.npy` files.
- The probabilities of the tile's **core** are written: from the tile's start up to the next tile's start. The overlap past it belongs to the next tile, so two tasks never write the same voxels. The core must cover whole chunks (shards on zarr v3) of the store, which is checked before ilastik runs; `ilastik_tile` allocates the store with one tile stride per block for this.

The margin defaults to 3.5 x the largest effective sigma of the project's features (1.5 x the sigma for the structure tensor, which smooths a second time), none along z for 2D features. Tiles must be planned at level 0.

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map (keys below) |
| `local_input_zarr` | path | Raw OME-Zarr image, or a `NO_*` sentinel when `input_zarr_uri` is given |
| `input_zarr_uri` | val | Raw image given as a path string (not staged), or empty |
| `master_output_zarr` | path | Probability store to write into |
| `project` | path | ilastik project (`.ilp`) |

## Settings (`meta`)
| Key | Description | Default |
| --- | --- | --- |
| `t_min`, `t_max` | Timepoints (half-open) | every timepoint |
| `z_min` ... `x_max` | The tile (half-open, voxels of level 0, overlap included) | the whole image |
| `z_core_max`, `y_core_max`, `x_core_max` | End of the part this task writes (the next tile's start) | the tile's end |
| `halo` | Margin read around the tile, in voxels | from the project's features |
| `c_index` | Input channel given to ilastik | 0 |
| `resolution_level` | Level the tile bounds are in (only 0) | 0 |

## Output
| Name | Type | Description |
| --- | --- | --- |
| `zarr` | `tuple(meta, master_output_zarr)` | The store the probabilities were written to |
| `versions` | path | `versions.yml` |
