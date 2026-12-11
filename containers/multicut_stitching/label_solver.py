#!/usr/bin/env python3

"""Concatenate every tile's `local_graph.json` contribution for one source
image and solve one multicut problem, producing a single global label
mapping (Module 5: LABEL_SOLVER).

Node IDs in every `local_graph.json` are already globally unique (offset by
`tile_index * label_offset_step` in Module 4), so no rejoining against tile
metadata is needed here -- this module just merges edges/disaffinities and
solves.

With `--sequential`, every node of every tile (the `nodes` of each local
graph) is mapped to its stitched object's number, 1..N, so the fused labels
have no gaps from the tile offsets. Without it, only the nodes in an edge are
mapped, each to the smallest node ID of its object.
"""

import argparse
import json

import numpy as np

from label_matching import sequential_mapping, solve_global_multicut


def _load_local_graph(path: str) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)

    # A tile with no edges round-trips its empty `edges` list as shape (0,),
    # not (0, 2) -- reshape explicitly so concatenation across tiles works.
    edges = np.asarray(data["edges"], dtype=np.uint64).reshape(-1, 2)
    disaffinities = np.asarray(data["disaffinities"], dtype=np.float32)
    nodes = np.asarray(data["nodes"], dtype=np.uint64) if "nodes" in data else None
    return edges, disaffinities, nodes


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser()

    parser.add_argument("--local-graphs", type=str, nargs="+", required=True)
    parser.add_argument("--beta", type=float, default=0.5)
    parser.add_argument(
        "--sequential",
        action="store_true",
        help="Map every node to its object's number 1..N (needs the `nodes` of every local graph).",
    )
    parser.add_argument("--output", type=str, required=True)

    return parser


def main() -> None:
    args = build_arg_parser().parse_args()

    edge_list = []
    disaffinity_list = []
    node_list = []
    without_nodes = []
    for path in args.local_graphs:
        edges, disaffinities, nodes = _load_local_graph(path)
        edge_list.append(edges)
        disaffinity_list.append(disaffinities)
        if nodes is None:
            without_nodes.append(path)
        else:
            node_list.append(nodes)

    if args.sequential and without_nodes:
        raise SystemExit(
            f"--sequential needs the node list of every tile, but {len(without_nodes)} local graph(s) "
            f"have none (written by an older LOCAL_LABEL_MATCHER), e.g. {without_nodes[0]}. "
            "Run LOCAL_LABEL_MATCHER again for this image."
        )

    label_mapping = solve_global_multicut(edge_list, disaffinity_list, beta=args.beta)

    if args.sequential:
        label_mapping = sequential_mapping(label_mapping, node_list)
        n_objects = max(label_mapping.values(), default=0)
        print(f"Numbered {n_objects} object(s) 1..{n_objects} from {len(label_mapping)} node(s)")

    with open(args.output, "w", encoding="utf-8") as handle:
        json.dump(label_mapping, handle)

    print(f"Wrote {len(label_mapping)} label mapping(s) to {args.output}")


if __name__ == "__main__":
    main()
