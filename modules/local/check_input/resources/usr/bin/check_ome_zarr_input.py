#!/usr/bin/env python3
"""Can an OME-Zarr input be used as it is, or must it be converted first?

Reads the metadata only (never the pixels), with the ZarrSmith reader every later step uses, and
writes one word to --verdict: `use` (read it as it is) or `convert` (CONVERSION writes a
copy ZarrSmith can read). Problems a conversion cannot fix stop the task with a message saying
what to change: a plate, well or bioformats2raw root instead of an image, a label image, a
resolution level or a channel index the row asks for that the image does not have.

    check_ome_zarr_input.py --image crop.ome.zarr --id crop --verdict verdict.txt --report crop_input_check.json \
        --levels 0 --channels 3 --tile-size-y 256 --tile-size-x 256

--no-convert (a remote store, read in place, or the row's convert = never) turns a `convert`
verdict into an error, since no copy will be made.
"""
from __future__ import annotations

import argparse
import json
import re
import sys


class Refused(Exception):
    """The input cannot be used, and converting it would not help."""


def open_group(image: str, storage_options: dict | None):
    import zarr
    from zarrsmith.utils.remote import is_remote, remote_store

    if is_remote(image):
        return zarr.open_group(remote_store(image, storage_options=storage_options), mode="r")
    return zarr.open_group(image, mode="r")


def ome_attrs(group) -> dict:
    attrs = dict(group.attrs)
    return dict(attrs.get("ome", attrs))  # NGFF 0.5 nests under "ome"; 0.4 does not


def channel_indices(specs: list[str]) -> list[int]:
    """Channel indices of the row's channel columns (`;`, `,` or space-separated)."""
    indices = []
    for spec in specs:
        for token in re.split(r"[\s,;]+", spec.strip()):
            if not token:
                continue
            if not re.fullmatch(r"\d+", token):
                raise Refused(f"channel '{token}' is not a channel index: the channel columns take indices "
                              "(0, 1, ...), counted from 0.")
            indices.append(int(token))
    return indices


def check(args) -> tuple[str, list[str], list[str], dict]:
    """(verdict, reasons, warnings, summary)."""
    from zarrsmith.microscope_manager import ZarrManager

    storage_options = json.loads(args.storage_options) if args.storage_options else None
    try:
        group = open_group(args.image, storage_options)
    except Exception as e:  # noqa: BLE001 - any failure to open means: convert it
        return "convert", [f"not a Zarr store ZarrSmith can open ({type(e).__name__}: {e})"], [], {}

    ome = ome_attrs(group)
    if "plate" in ome or "well" in ome:
        kind = "plate" if "plate" in ome else "well"
        example = f"{args.source.rstrip('/')}/{'A/01/0' if kind == 'plate' else '0'}"
        raise Refused(f"it is an OME-Zarr {kind}, not an image: give one of its field images, e.g. {example}.")
    if "bioformats2raw.layout" in ome or "bioformats2raw.layout" in dict(group.attrs):
        raise Refused(f"it is a bioformats2raw folder of images, not an image: give one of them, e.g. "
                      f"{args.source.rstrip('/')}/0.")
    if "multiscales" not in ome:
        return "convert", ["no OME-NGFF multiscales metadata"], [], {}

    try:
        md = ZarrManager(args.image, mode="r", storage_options=storage_options).metadata
    except Exception as e:  # noqa: BLE001
        return "convert", [f"ZarrSmith cannot read its metadata ({type(e).__name__}: {e})"], [], {}

    axes = str(md["axes"])
    sizes = [tuple(s) for s in md["size"]]
    chunks = [tuple(c) for c in md["chunksize"]]
    summary = {"ngff_version": md.get("ngff_version"), "axes": axes, "levels": len(sizes),
               "shape": list(sizes[0]), "chunks": list(chunks[0]), "dtype": str(md.get("dtype")),
               "channel_names": md.get("channel_names")}
    if md.get("is_label"):
        raise Refused("it holds labels, not an intensity image: give the image the labels belong to.")

    for level in args.levels:
        if level >= len(sizes):
            raise Refused(f"the row reads resolution level {level}, but the image has level{'s 0 to' if len(sizes) > 1 else ''} "
                          f"{len(sizes) - 1}: give a level it has, or set num_levels to convert it with more levels.")

    n_channels = sizes[0][axes.index("c")] if "c" in axes else 1
    for index in channel_indices(args.channels):
        if index >= n_channels:
            names = md.get("channel_names") or []
            listed = f" ({', '.join(f'{i}: {n}' for i, n in enumerate(names))})" if names else ""
            raise Refused(f"the row asks for channel {index}, but the image has {n_channels} channel"
                          f"{'s' if n_channels != 1 else ''}{listed}, counted from 0.")

    warnings = []
    for axis, tile in (("y", args.tile_size_y), ("x", args.tile_size_x)):
        if axis in axes:
            chunk = chunks[0][axes.index(axis)]
            limit = tile if tile else 2048
            if chunk > limit:
                warnings.append(f"its chunks are {chunk} voxels along {axis}, more than "
                                f"{'the tiles (' + str(tile) + ')' if tile else str(limit)}: every tile then reads "
                                "whole chunks, which is slower; set chunk_size to convert it with smaller chunks.")
    return "use", [], warnings, summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--image", required=True, help="the OME-Zarr: a local path or a remote address")
    parser.add_argument("--id", required=True, help="the dataset id, for the messages")
    parser.add_argument("--source", default=None, help="where the image is, for the messages (default: --image)")
    parser.add_argument("--verdict", required=True, help="file to write `use` or `convert` to")
    parser.add_argument("--report", required=True, help="JSON file with the verdict, its reasons and the image's layout")
    parser.add_argument("--levels", type=int, nargs="*", default=[], help="resolution levels the row reads")
    parser.add_argument("--channels", nargs="*", default=[], help="the row's channel columns (indices)")
    parser.add_argument("--tile-size-y", type=int, default=None, help="tile size in y, in voxels, if known")
    parser.add_argument("--tile-size-x", type=int, default=None, help="tile size in x, in voxels, if known")
    parser.add_argument("--no-convert", action="store_true",
                        help="no copy will be made (a remote store, or convert = never): `convert` is an error")
    parser.add_argument("--no-convert-reason", default="convert = never",
                        help="why no copy will be made, for the message")
    parser.add_argument("--storage_options", default="", help="JSON storage options for a remote store")
    args = parser.parse_args()
    args.source = args.source or args.image

    try:
        verdict, reasons, warnings, summary = check(args)
    except Refused as e:
        print(f"{args.id}: {args.source} cannot be used: {e}", file=sys.stderr)
        sys.exit(2)

    report = {"dataset_id": args.id, "image": args.source, "verdict": verdict, "reasons": reasons,
              "warnings": warnings, **summary}
    with open(args.report, "w") as f:
        json.dump(report, f, indent=2)
    for w in warnings:
        print(f"{args.id}: warning: {w}", file=sys.stderr)
    if verdict == "convert" and args.no_convert:
        print(f"{args.id}: {args.source} cannot be used as it is ({'; '.join(reasons)}), and it is not converted "
              f"({args.no_convert_reason}).", file=sys.stderr)
        sys.exit(2)
    with open(args.verdict, "w") as f:
        f.write(verdict)
    if verdict == "use":
        print(f"{args.id}: used as it is (OME-Zarr {summary['ngff_version']}, axes {summary['axes']}, "
              f"{summary['levels']} level{'s' if summary['levels'] != 1 else ''}, chunks {summary['chunks']}).")
    else:
        print(f"{args.id}: converted first: {'; '.join(reasons)}.")


if __name__ == "__main__":
    main()
