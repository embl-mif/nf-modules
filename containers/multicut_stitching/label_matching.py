#!/usr/bin/env python3

"""Build one tile's contribution to a region-adjacency-graph (RAG) +
multicut stitching problem (Module 4: LOCAL_LABEL_MATCHER).

Graph node IDs are Cellpose label IDs offset by `tile_index * label_offset_step`
so they're globally unique across all tiles of one source image -- each
tile's Cellpose output independently restarts labeling at 1, and a boundary
edge connects a label from *this* tile to a label from a *neighbor* tile, so
both sides need to already agree on one global numbering before any edge is
built. That's why a neighbor's own `tile_index` has to be known here too, not
just this tile's -- offsetting a neighbor's labels with the wrong constant
would silently disagree with what the neighbor's own task uses when it later
contributes its own edges.

LABEL_SOLVER (Module 5) concatenates every tile's edges/disaffinities and
solves one multicut problem per source image. Each tile also lists its own
node IDs (`nodes`), so LABEL_SOLVER can number every stitched object 1..N
(`sequential_mapping`): the offsets only keep tiles apart while stitching and
never reach the fused labels.

The RAG-construction and multicut-solving core (`_halo_faces`,
`_add_boundary_edges`, `build_local_graph`, `_compute_edge_costs`,
`solve_global_multicut`, `relabel_segmentation`) is adapted from squirrel's
`stitching.py`
(https://github.com/embl-ic/squirrel/blob/main/squirrel/library/stitching.py,
GPL-3.0), with `_direction_axis` added to fix an axis-mapping bug in the
original that assumed 3D tiles unconditionally. squirrel is GPL-3.0 while
this repository is MIT-licensed -- flag this divergence to whoever owns
licensing decisions before distributing this file.
"""

import argparse
import json
from typing import Any

import numpy as np

# Level-0 array of a tile label store written by ngff-zarr (CELLPOSE_SAM_ZARR_MIF so far);
# only used when the store's NGFF metadata does not name its level-0 dataset.
LEGACY_LABEL_ARRAY_PATH = "scale0/nuclei_labels"
SPATIAL_AXES = ("z", "y", "x")

_DIRECTION_AXIS_3D = {"behind": 0, "bottom": 1, "right": 2}
_DIRECTION_AXIS_2D = {"bottom": 0, "right": 1}


def _direction_axis(direction: str, ndim: int) -> int:
    """Map a direction name to its array axis, for either a 2D or 3D tile.

    The original prototype hardcoded `{"behind": 0, "bottom": 1, "right": 2}`,
    which assumes `dims = (z, y, x)` -- correct for 3D tiles, but wrong for 2D
    ones (`dims = (y, x)`): `"right"` would map to axis 2, out of range, and
    `"bottom"` would map to axis 1, which for a 2D array is actually `x`.
    """
    if ndim == 3:
        mapping = _DIRECTION_AXIS_3D
    elif ndim == 2:
        mapping = _DIRECTION_AXIS_2D
    else:
        raise ValueError(f"Unsupported segmentation ndim={ndim}, expected 2 or 3")

    if direction not in mapping:
        raise ValueError(f"direction={direction!r} is not valid for a {ndim}D segmentation (no z axis)")

    return mapping[direction]


def _halo_faces(direction: str, ndim: int, overlap: tuple[int, ...]) -> tuple[tuple, tuple]:
    """
    Return matching halo slices for one neighbouring tile.

    Parameters
    ----------
    direction : {"right", "bottom", "behind"}
    ndim : int
    overlap : tuple[int]

    Returns
    -------
    this_face, neighbour_face : tuple[slice]
    """
    axis = _direction_axis(direction, ndim)

    this_face = []
    neighbour_face = []

    for ax in range(ndim):
        o = overlap[ax]

        if ax == axis:
            if o == 0:
                # No true overlap band to compare (adjacent tiles share zero
                # pixels), so fall back to a 1px touching-adjacency
                # comparison: this tile's last row/column against the
                # neighbour's first one. Weaker evidence than a real halo --
                # see label_matching.py's module docstring discussion -- but
                # strictly better than the empty-vs-empty no-op this used to
                # produce, which meant zero cross-tile edges were ever built
                # when overlap was 0. Also sidesteps that `slice(-0, None)`
                # is `slice(0, None)` (the whole axis), not an empty band,
                # since `-0 == 0` in Python.
                this_face.append(slice(-1, None))
                neighbour_face.append(slice(0, 1))
            else:
                # positive halo of this tile
                this_face.append(slice(-o, None))
                # negative halo of neighbour
                neighbour_face.append(slice(0, o))
        else:
            this_face.append(slice(None))
            neighbour_face.append(slice(None))

    return tuple(this_face), tuple(neighbour_face)


def _add_boundary_edges(edge_dict, seg, neighbour, direction, overlap, background):
    """Compute overlap-derived disaffinities for one neighbouring tile."""
    import bioimage_cpp as bic

    this_face, neighbour_face = _halo_faces(direction, seg.ndim, overlap)

    table = bic.utils.segmentation_overlap(
        np.ascontiguousarray(seg[this_face], dtype="uint64"),
        np.ascontiguousarray(neighbour[neighbour_face], dtype="uint64"),
    ).overlap_table()

    if table.shape[0] == 0:
        return

    # Compute normalized overlaps exactly as in bioimage-py

    label_a = table["label_a"]
    label_b = table["label_b"]
    counts = table["count"].astype(np.float64)

    # Total overlap size of each label_a
    unique_a, inverse = np.unique(label_a, return_inverse=True)

    size_a = np.zeros(len(unique_a), dtype=np.float64)
    np.add.at(size_a, inverse, counts)

    overlap_fraction = counts / size_a[inverse]

    # Convert to disaffinities

    for la, lb, frac in zip(label_a, label_b, overlap_fraction):
        if la == background or lb == background:
            continue

        edge = (min(int(la), int(lb)), max(int(la), int(lb)))

        # If multiple overlap entries exist for the same edge,
        # keep the strongest overlap (smallest disaffinity),
        # matching the original implementation.
        disaffinity = 1.0 - frac

        if edge in edge_dict:
            edge_dict[edge] = min(edge_dict[edge], disaffinity)
        else:
            edge_dict[edge] = disaffinity


def build_local_graph(
    seg,
    overlap,
    right=None,
    bottom=None,
    behind=None,
    background=0,
    default_disaffinity=0.9,
    n_workers=1,
):
    """
    Build the graph contribution of one tile.

    Parameters
    ----------
    seg : ndarray
        Tile segmentation including overlap, with node IDs already offset to
        be globally unique across the whole source image (see `_offset_labels`).
    overlap : tuple[int]
        Overlap width in pixels, in the same axis order as `seg.shape`
        (`(z, y, x)` for a 3D tile, `(y, x)` for a 2D one).
    right, bottom, behind : ndarray | None
        Forward neighbouring tiles, already offset the same way.

    Returns
    -------
    edges : (N, 2) ndarray
    disaffinities : (N,) ndarray
    """
    import bioimage_cpp as bic

    # Graph edges inside one tile get the default disaffinity

    rag = bic.graph.region_adjacency_graph(seg, number_of_threads=n_workers)

    edge_dict = {}

    for u, v in rag.uv_ids():
        if u == background or v == background:
            continue
        edge_dict[(min(u, v), max(u, v))] = default_disaffinity

    # Boundary edges get disaffinities based on overlap with objects in the neighbouring tile

    for direction, neighbour in (("right", right), ("bottom", bottom), ("behind", behind)):
        if neighbour is None:
            continue

        _add_boundary_edges(
            edge_dict=edge_dict,
            seg=seg,
            neighbour=neighbour,
            direction=direction,
            overlap=overlap,
            background=background,
        )

    edges = np.asarray(list(edge_dict.keys()), dtype=np.uint64)
    if len(edges) == 0:
        edges = np.empty((0, 2), dtype=np.uint64)

    disaffinities = np.asarray(list(edge_dict.values()), dtype=np.float32)

    return edges, disaffinities


def _compute_edge_costs(disaffinities: np.ndarray, beta: float = 0.5, eps: float = 1e-6) -> np.ndarray:
    """Convert disaffinities in [0, 1] into multicut edge costs.

    Positive cost => attractive (merge), negative => repulsive (keep separate).
    `beta` adds a uniform shift independent of the observed disaffinity: at
    beta=0.5 it contributes nothing; raising beta above 0.5 shifts every edge's
    cost down (towards repulsive), biasing the solve towards more, smaller
    separate objects; lowering it below 0.5 shifts costs up, biasing towards
    merging more tiles' labels together. Verified empirically (not just
    derived), since this formula is unchanged from the original prototype.
    """
    p = np.clip(disaffinities, eps, 1.0 - eps)

    costs = np.log((1.0 - p) / p)
    costs += np.log((1.0 - beta) / beta)

    return costs.astype(np.float32)


def solve_global_multicut(
    edge_list: list[np.ndarray],
    disaffinity_list: list[np.ndarray],
    beta: float = 0.5,
) -> dict[int, int]:
    """Solve one multicut problem over every tile's local graph contribution
    (Module 5: LABEL_SOLVER).

    Parameters
    ----------
    edge_list : list[np.ndarray]
        Per-tile edge arrays from `build_local_graph`, each shape (N, 2), node
        IDs already globally unique (offset by `tile_index * label_offset_step`).
    disaffinity_list : list[np.ndarray]
        Corresponding per-tile disaffinity arrays.
    beta : float
        Prior parameter for the multicut cost transform.

    Returns
    -------
    label_mapping : dict[int, int]
        Global node ID -> the smallest global node ID of its stitched object,
        for every node ID that appears in at least one edge. Objects are the
        connected components of the edges the multicut keeps (does not cut);
        the multicut's own node labels are not used as objects, because nodes
        with no path between them can share a label (nothing separates them).
        Using a node ID as the object's ID keeps every ID unique without a
        new numbering. A node that never touches another label (no in-tile
        neighbor, no boundary overlap) has no entry here -- callers must fall
        back to the node's own ID unchanged (it's already globally unique via
        the offset scheme and needs no merging), not treat a missing key as
        an error. `sequential_mapping` turns this into a mapping of every node
        to an object number 1..N.
    """
    import nifty.graph as ng
    import nifty.graph.opt.multicut as nmc

    # Merge all local graphs
    edges = np.concatenate(edge_list, axis=0)

    if len(edges) == 0:
        return {}

    disaffinities = np.concatenate(disaffinity_list)

    # Remove duplicate edges (a boundary edge is built independently by both
    # tiles on either side of it, so it appears twice). Keep the strongest
    # attraction (= smallest disaffinity).
    edge_dict: dict[tuple[int, int], float] = {}
    for edge, dis in zip(edges, disaffinities):
        key = (min(int(edge[0]), int(edge[1])), max(int(edge[0]), int(edge[1])))

        if key in edge_dict:
            edge_dict[key] = min(edge_dict[key], dis)
        else:
            edge_dict[key] = dis

    # Convert back to arrays
    edges = np.asarray(list(edge_dict.keys()), dtype=np.uint64)
    disaffinities = np.asarray(list(edge_dict.values()), dtype=np.float32)

    # Relabel graph nodes to a dense index set
    graph_labels = np.unique(edges.ravel())
    dense_edges = np.searchsorted(graph_labels, edges)

    # Build graph
    graph = ng.UndirectedGraph(len(graph_labels))
    graph.insertEdges(dense_edges)

    # Compute multicut costs
    costs = _compute_edge_costs(disaffinities, beta=beta)

    # Solve
    objective = nmc.multicutObjective(graph, costs)
    solver = objective.kernighanLinFactory().create(objective)
    node_labels = solver.optimize()

    # Objects: connected components of the edges joining nodes of the same multicut label
    # (a union-find over the kept edges). Each object takes its smallest node ID.
    node_labels = np.asarray(node_labels)
    kept = dense_edges[node_labels[dense_edges[:, 0]] == node_labels[dense_edges[:, 1]]]
    parent = np.arange(len(graph_labels))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for u, v in kept:
        ru, rv = find(int(u)), find(int(v))
        if ru != rv:
            parent[max(ru, rv)] = min(ru, rv)  # the root stays the smallest index of its object

    # graph_labels is sorted, so the smallest index of an object is its smallest node ID
    return {int(label): int(graph_labels[find(i)]) for i, label in enumerate(graph_labels)}


def sequential_mapping(label_mapping: dict[int, int], node_lists: list[np.ndarray]) -> dict[int, int]:
    """Number the stitched objects 1..N (LABEL_SOLVER's default).

    Parameters
    ----------
    label_mapping : dict[int, int]
        Output of `solve_global_multicut`: node ID -> smallest node ID of its
        object, for the nodes that appear in an edge.
    node_lists : list[np.ndarray]
        Every non-background node ID of every tile (the `nodes` of each local
        graph), so that nodes touching nothing are numbered too.

    Returns
    -------
    dict[int, int]
        Every node ID -> its object's number. Objects are numbered in the order
        of their smallest node ID: tile by tile, then by Cellpose label. The
        mapping must cover every node: a node left out would keep its offset ID
        in the fused labels and could clash with a new number, which is why the
        caller passes the nodes of every tile.
    """
    arrays = [np.asarray(nodes, dtype=np.uint64).ravel() for nodes in node_lists]
    arrays.append(np.asarray(list(label_mapping), dtype=np.uint64))
    all_nodes = np.unique(np.concatenate(arrays))  # sorted
    roots = np.fromiter((label_mapping.get(int(n), int(n)) for n in all_nodes), dtype=np.uint64,
                        count=len(all_nodes))
    _, object_index = np.unique(roots, return_inverse=True)  # sorted roots = order of smallest node ID
    return {int(n): int(i) + 1 for n, i in zip(all_nodes, object_index.ravel())}


def _present_labels(seg: np.ndarray, background: int = 0) -> np.ndarray:
    """Sorted non-background label IDs of `seg`, read one slab at a time.

    A table of present IDs (one bool per ID up to the largest) instead of
    `np.unique`, which would sort a full copy of the tile. Call it on the
    tile's own Cellpose labels, before the offset makes the IDs large.
    """
    max_label = int(seg.max()) if seg.size else 0
    present = np.zeros(max_label + 1, dtype=bool)
    for slab in seg.reshape(seg.shape[0], -1) if seg.ndim > 1 else (seg,):
        present[slab] = True
    if 0 <= background <= max_label:
        present[background] = False
    return np.flatnonzero(present)


def check_offset_step(labels: np.ndarray, step: int, name: str = "the tile") -> None:
    """Refuse a tile whose largest label reaches the offset step: its ids would run into the next
    tile's (tile_index * step + label), and objects of different tiles would be merged.

    `labels` are the tile's own non-background ids, sorted (`_present_labels`).
    """
    if step < 1:
        raise ValueError(f"--label-offset-step must be at least 1, got {step}.")
    if labels.size and int(labels[-1]) >= step:
        raise ValueError(
            f"{name}: its largest label is {int(labels[-1])}, not below the label offset step {step}: "
            f"ids of neighbouring tiles would overlap. Raise --label_offset_step above {int(labels[-1])}, "
            f"or use smaller tiles."
        )


def relabel_segmentation(
    seg: np.ndarray,
    label_mapping: dict[int, int],
    background: int = 0,
) -> np.ndarray:
    """Apply a global label mapping to one tile's segmentation.

    `seg` must already be in global-node-id space (i.e. already passed
    through `_offset_labels` with this tile's own `tile_index`) -- the
    `label_mapping.get(int(label), int(label))` fallback below is only
    correct because a node ID absent from `label_mapping` is, by
    construction, already globally unique (see Module 5's
    `solve_global_multicut` docstring), not because any arbitrary local
    label happens to be globally unique on its own.

    Parameters
    ----------
    seg : np.ndarray
    label_mapping : dict[int, int]
        Output of `solve_global_multicut`.
    background : int

    Returns
    -------
    relabeled : np.ndarray
    """
    labels, inverse = np.unique(seg, return_inverse=True)

    new_labels = labels.copy()

    for i, label in enumerate(labels):
        if label == background:
            continue
        new_labels[i] = label_mapping.get(int(label), int(label))

    return new_labels[inverse].reshape(seg.shape)


def _offset_labels(seg: np.ndarray, offset: int, background: int = 0) -> np.ndarray:
    """Shift every non-background label by `offset` to make it globally unique.

    Kept as uint32 to match what the original prototype's manual `+ 2**16`
    offset test exercised against `bic.graph.region_adjacency_graph` -- callers
    must keep `label_offset_step * max(tile_index) + max(local_label)` under
    2**32, which is why this raises rather than silently wrapping.
    """
    max_value = (int(seg.max()) if seg.size else 0) + offset
    if max_value > np.iinfo(np.uint32).max:
        raise ValueError(
            f"Offset label {max_value} exceeds uint32 range ({np.iinfo(np.uint32).max}) -- "
            "reduce --label-offset-step or the number of tiles per source image"
        )

    offset_seg = seg.astype(np.uint32)
    mask = offset_seg != background
    offset_seg[mask] = offset_seg[mask] + np.uint32(offset)
    return offset_seg


def _multiscales(attrs: dict) -> dict | None:
    """First multiscales entry: under "ome" for NGFF 0.5/0.6, on the group for 0.4."""
    entries = (attrs.get("ome") or {}).get("multiscales") or attrs.get("multiscales") or []
    return entries[0] if entries else None


def _axis_names(multiscales: dict | None, ndim: int) -> list[str] | None:
    """Axis names of level 0 (NGFF 0.4/0.5 ``axes``), or None when not recorded."""
    axes = (multiscales or {}).get("axes")
    if not axes:
        return None
    names = [a["name"] if isinstance(a, dict) else str(a) for a in axes]
    return names if len(names) == ndim else None


class _SpatialView:
    """Lazy view of a label array with its non-spatial axes (t, c) fixed at one index, so
    indexing it reads only the requested part of the store, e.g. a neighbour's halo band."""

    def __init__(self, array, fixed: dict[int, int]):
        self._array = array
        self._fixed = fixed
        self.shape = tuple(n for i, n in enumerate(array.shape) if i not in fixed)
        self.ndim = len(self.shape)

    def __getitem__(self, key):
        key = key if isinstance(key, tuple) else (key,)
        key = list(key) + [slice(None)] * (self.ndim - len(key))
        full, spatial = [], iter(key)
        for i in range(self._array.ndim):
            full.append(self._fixed[i] if i in self._fixed else next(spatial))
        return self._array[tuple(full)]


def _level0(path: str):
    """(level-0 array, its axis names or None) of a tile label store.

    The level-0 array is the first dataset of the store's NGFF ``multiscales``, so stores
    from ngff-zarr (``scale0/nuclei_labels``) and from ZarrSmith (``0``) both work; a
    store without that metadata falls back to the ngff-zarr path.
    """
    import zarr

    group = zarr.open_group(path, mode="r")
    multiscales = _multiscales(group.attrs.asdict())
    datasets = (multiscales or {}).get("datasets") or []
    array = group[datasets[0]["path"]] if datasets else group[LEGACY_LABEL_ARRAY_PATH]
    return array, _axis_names(multiscales, array.ndim)


def time_size(path: str) -> int:
    """Number of timepoints of a tile label store: the size of its t axis, 1 without one."""
    array, names = _level0(path)
    return int(array.shape[names.index("t")]) if names and "t" in names else 1


def _open_label_array(path: str, t_index: int = 0):
    """Level 0 of a tile label store at timepoint ``t_index`` of the store (its t axis),
    reduced to its spatial axes (zyx or yx). The other non-spatial axes (c) must have size 1:
    the pipeline stitches one channel per tile.
    """
    array, names = _level0(path)
    if names is not None:
        extra = [i for i, name in enumerate(names) if name not in SPATIAL_AXES]
    else:
        # No axis names (e.g. NGFF 0.6 coordinate systems): leading axes beyond zyx.
        extra = list(range(max(0, array.ndim - 3)))
    t_axis = names.index("t") if names and "t" in names else None
    if t_axis is not None and not 0 <= t_index < array.shape[t_axis]:
        raise ValueError(f"{path}: timepoint {t_index} out of range for {array.shape[t_axis]} timepoint(s).")
    if t_axis is None and t_index != 0:
        raise ValueError(f"{path}: no t axis, but timepoint {t_index} was asked for.")
    big = {names[i] if names else i: array.shape[i] for i in extra if i != t_axis and array.shape[i] != 1}
    if big:
        raise ValueError(f"{path}: non-spatial axes must have size 1 to be stitched, got {big}.")
    return _SpatialView(array, {i: (t_index if i == t_axis else 0) for i in extra})


def _load_full(path: str, t_index: int = 0) -> np.ndarray:
    return np.asarray(_open_label_array(path, t_index)[:])


def _load_halo_band(path: str, direction: str, ndim: int, overlap: tuple[int, ...],
                    t_index: int = 0) -> np.ndarray:
    """Read only the shared halo band from a neighbor's zarr store -- never
    the full neighbor tile. Safe to re-slice inside `_add_boundary_edges`
    (it recomputes the same `neighbour_face` and reapplies it): this band's
    size along the tested axis already equals `overlap[axis]` (or 1, for the
    touching-adjacency fallback `_halo_faces` uses when `overlap[axis]` is
    0), so re-slicing with the same face on it is a no-op."""
    _, neighbour_face = _halo_faces(direction, ndim, overlap)
    array = _open_label_array(path, t_index)
    return np.ascontiguousarray(array[neighbour_face])


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser()

    parser.add_argument("--self-path", type=str, required=True)
    parser.add_argument("--tile-index", type=int, required=True)
    parser.add_argument("--label-offset-step", type=int, required=True)

    parser.add_argument("--tile-overlap-x", type=int, required=True)
    parser.add_argument("--tile-overlap-y", type=int, required=True)
    parser.add_argument("--tile-overlap-z", type=int, default=None)

    parser.add_argument("--right-path", type=str, default=None)
    parser.add_argument("--right-tile-index", type=int, default=None)
    parser.add_argument("--bottom-path", type=str, default=None)
    parser.add_argument("--bottom-tile-index", type=int, default=None)
    parser.add_argument("--behind-path", type=str, default=None)
    parser.add_argument("--behind-tile-index", type=int, default=None)

    parser.add_argument("--background", type=int, default=0)
    parser.add_argument("--default-disaffinity", type=float, default=0.9)

    # Time-lapses: a tile store (and its neighbours' stores) holds a batch of timepoints along t.
    # The graph is built for each timepoint, and --output names one file per timepoint with "{t}",
    # the timepoint of the time-lapse: --t-min (the store's first timepoint) + the index along t.
    parser.add_argument("--t-min", type=int, default=0,
                        help="Timepoint of the time-lapse at the first t index of the stores.")
    parser.add_argument("--output", type=str, required=True,
                        help='Graph JSON; with "{t}" in it, one per timepoint of a store with a t axis.')

    return parser


def main() -> None:
    args = build_arg_parser().parse_args()
    n_times = time_size(args.self_path)
    if "{t}" not in args.output and n_times != 1:
        raise ValueError(f"{args.self_path} holds {n_times} timepoints: give --output a name with "
                         '"{t}" to write one graph per timepoint.')
    for t_index in range(n_times):
        output = args.output.replace("{t}", str(args.t_min + t_index))
        match_timepoint(args, t_index, output)


def match_timepoint(args, t_index: int, output: str) -> None:
    """The local graph of the tile at index ``t_index`` of its t axis, written to ``output``."""
    self_seg = _load_full(args.self_path, t_index)
    ndim = self_seg.ndim

    if ndim == 3:
        if args.tile_overlap_z is None:
            raise ValueError("--tile-overlap-z is required for a 3D segmentation")
        overlap = (args.tile_overlap_z, args.tile_overlap_y, args.tile_overlap_x)
    elif ndim == 2:
        overlap = (args.tile_overlap_y, args.tile_overlap_x)
    else:
        raise ValueError(f"Unsupported segmentation ndim={ndim}, expected 2 or 3")

    self_offset = args.tile_index * args.label_offset_step
    # every node of this tile, for LABEL_SOLVER's 1..N numbering (also the ones without edges)
    present = _present_labels(self_seg, args.background)
    check_offset_step(present, args.label_offset_step, args.self_path)
    nodes = present.astype(np.uint64) + np.uint64(self_offset)
    self_seg = _offset_labels(self_seg, self_offset, args.background)

    neighbor_args = {
        "right": (args.right_path, args.right_tile_index),
        "bottom": (args.bottom_path, args.bottom_tile_index),
        "behind": (args.behind_path, args.behind_tile_index),
    }

    neighbors: dict[str, Any] = {}
    for direction, (path, neighbor_tile_index) in neighbor_args.items():
        if path is None:
            continue
        if neighbor_tile_index is None:
            raise ValueError(f"--{direction}-path was given without --{direction}-tile-index")

        band = _load_halo_band(path, direction, ndim, overlap, t_index)
        neighbors[direction] = _offset_labels(
            band, neighbor_tile_index * args.label_offset_step, args.background
        )

    edges, disaffinities = build_local_graph(
        seg=self_seg,
        overlap=overlap,
        right=neighbors.get("right"),
        bottom=neighbors.get("bottom"),
        behind=neighbors.get("behind"),
        background=args.background,
        default_disaffinity=args.default_disaffinity,
    )

    with open(output, "w", encoding="utf-8") as handle:
        json.dump({"edges": edges.tolist(), "disaffinities": disaffinities.tolist(), "nodes": nodes.tolist()}, handle)

    print(f"Wrote {len(edges)} edge(s) and {len(nodes)} node(s) to {output}")


if __name__ == "__main__":
    main()

