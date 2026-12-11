# LABEL_SOLVER

Concatenates the local graphs of all tiles of one source image and solves a single multicut problem, producing the global label mapping used to stitch per-tile segmentations.

**Numbering:** the objects are numbered 1..N, in the order of their smallest node ID (tile by tile, then by Cellpose label). The mapping lists every node of every tile (the `nodes` of each local graph), also cells that touch no other label, so ZARRSMITH_FUSE_LABELS replaces every offset ID and the fused labels have no jumps of `label_offset_step`. A few numbers can still be missing from the fused image: a cell that lies only in the half of an overlap that the fusion drops, and that the multicut did not merge with the cell on the other side, gets a number but is not written. With `meta.sequential_labels = false`, only the nodes in an edge are mapped, each to the smallest node ID of its object (IDs keep the tile offset).

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map: `id`, `beta` (multicut prior, default 0.5), `sequential_labels` (default true). For a time-lapse, one solve per timepoint: `id` is `<image>_t<T>`, and objects are numbered 1..N within that timepoint |
| `local_graphs` | path | All `local_graph.json` files of the image, or of one timepoint of a time-lapse (from `LOCAL_LABEL_MATCHER`) |

## Output
| Name | Type | Description |
| --- | --- | --- |
| `global_mapping` | `tuple(meta, json)` | Global label mapping (`*.json`, `{"offset id": new_id}`) |

**Script:** `label_solver.py (with label_matching.py)` is in the image `ghcr.io/embl-mif/multicut_stitching:0.9.0`; its one copy is in [containers/multicut_stitching](../../../containers/multicut_stitching), with its tests in [tests/stitching](../../../tests/stitching).
