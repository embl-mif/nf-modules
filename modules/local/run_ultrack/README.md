# RUN_ULTRACK

Tracks cells over a whole time-lapse with Ultrack (GPU), from either ilastik foreground/contour probabilities or Cellpose/SAM instance labels. Writes the tracked segments into a preallocated OME-Zarr (Zarr v2 only), plus the tracks table and the lineage graph.

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map (`id`, `t_min`, `t_max`, `foreground_channel`, `distance_weight`, `scale_z` / `scale_y` / `scale_x`) |
| `local_labels_zarr`, `labels_zarr_uri` | path, val | Instance-label OME-Zarr staged as a path, or given as a path string (not staged); a `NO_*` placeholder and an empty string for the one not used, or both when probabilities are used |
| `local_foreground_zarr`, `foreground_zarr_uri` | path, val | ilastik foreground probabilities, the same way |
| `local_contours_zarr`, `contours_zarr_uri` | path, val | ilastik contour probabilities, the same way |
| `local_raw_zarr`, `raw_zarr_uri` | path, val | Raw image, the same way |
| `output_tracked_zarr` | path | Preallocated zarr the tracked labels are written to |
| `config_toml` | path | Ultrack configuration |

## Output
| Name | Type | Description |
| --- | --- | --- |
| `tracked_zarr` | `tuple(meta, output_tracked_zarr)` | Tracked label zarr |
| `tracks` | `tuple(meta, csv)` | Tracks table |
| `graph` | `tuple(meta, graph)` | Lineage graph |
| `versions` | path | `versions.yml` |
