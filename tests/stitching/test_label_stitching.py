"""Tests of the stitching scripts of LOCAL_LABEL_MATCHER and LABEL_SOLVER (label_matching.py,
label_solver.py in containers/multicut_stitching), run inside their image. See tests/README.md:

    docker run --rm -v "$PWD":/repo -w /repo ghcr.io/embl-mif/multicut_stitching:0.9.0 \
        python tests/stitching/test_label_stitching.py

They also run under pytest where it is installed. Every store is a few voxels.
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import zarr

from label_matching import check_offset_step, sequential_mapping

STEP = 1_000_000


def write_tile(path: Path, data: np.ndarray, axes: str) -> Path:
    """A tile label store as CELLPOSE_SAM_ZARR_MIF writes it: an OME-Zarr image with level 0 at "0"."""
    group = zarr.open_group(str(path), mode="w", zarr_format=2)
    group.create_array("0", data=data)
    group.attrs["multiscales"] = [{
        "version": "0.4",
        "axes": [{"name": a, "type": "time" if a == "t" else "space"} for a in axes],
        "datasets": [{"path": "0", "coordinateTransformations": [{"type": "scale", "scale": [1.0] * len(axes)}]}],
    }]
    return path


def run(*args: str) -> None:
    subprocess.run([sys.executable, *args], check=True, capture_output=True, text=True)


def script(name: str) -> str:
    """The script on the PATH of the image (or next to label_matching.py)."""
    import label_matching

    return str(Path(label_matching.__file__).with_name(name))


def match(tmp: Path, tile: str, index: int, right: str = None, t_min: int = None, output: str = None):
    args = [script("label_matching.py"), "--self-path", str(tmp / tile), "--tile-index", str(index),
            "--label-offset-step", str(STEP), "--tile-overlap-x", "2", "--tile-overlap-y", "2",
            "--output", str(tmp / output)]
    if right:
        args += ["--right-path", str(tmp / right), "--right-tile-index", str(index + 1)]
    if t_min is not None:
        args += ["--t-min", str(t_min)]
    run(*args)


def time_lapse_pair(tmp: Path) -> None:
    """Two tiles side by side (overlap 2 in x), two timepoints: object 1 of the left tile and object 3
    of the right one are the same cell at both timepoints; object 2 touches nothing, at t=0 only."""
    left = np.zeros((2, 8, 8), np.uint32)
    right = np.zeros((2, 8, 8), np.uint32)
    left[:, 2:5, 4:8] = 1
    right[:, 2:5, 0:2] = 3
    left[0, 6:8, 0:2] = 2
    write_tile(tmp / "left.ome.zarr", left, "tyx")
    write_tile(tmp / "right.ome.zarr", right, "tyx")


def test_time_lapse_graphs_one_per_timepoint_with_their_nodes():
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        time_lapse_pair(tmp)
        match(tmp, "left.ome.zarr", 0, right="right.ome.zarr", t_min=10, output="left_t{t}_local_graph.json")
        graphs = {t: json.loads((tmp / f"left_t{t}_local_graph.json").read_text()) for t in (10, 11)}
        assert graphs[10]["edges"] == [[1, STEP + 3]]
        assert graphs[10]["nodes"] == [1, 2]
        assert graphs[11]["nodes"] == [1]          # object 2 is gone at t=11
        assert not (tmp / "left_t12_local_graph.json").exists()


def test_solver_numbers_each_timepoint_1_to_n():
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        time_lapse_pair(tmp)
        match(tmp, "left.ome.zarr", 0, right="right.ome.zarr", t_min=10, output="left_t{t}_local_graph.json")
        match(tmp, "right.ome.zarr", 1, t_min=10, output="right_t{t}_local_graph.json")
        for t, expected in ((10, {"1": 1, "2": 2, str(STEP + 3): 1}), (11, {"1": 1, str(STEP + 3): 1})):
            out = tmp / f"map_t{t}.json"
            run(script("label_solver.py"), "--local-graphs", str(tmp / f"left_t{t}_local_graph.json"),
                str(tmp / f"right_t{t}_local_graph.json"), "--sequential", "--output", str(out))
            assert json.loads(out.read_text()) == expected


def test_a_store_without_time_writes_one_graph():
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        tile = np.zeros((8, 8), np.uint32)
        tile[1:3, 1:3] = 5
        write_tile(tmp / "tile.ome.zarr", tile, "yx")
        match(tmp, "tile.ome.zarr", 2, output="tile_local_graph.json")
        graph = json.loads((tmp / "tile_local_graph.json").read_text())
        assert graph == {"edges": [], "disaffinities": [], "nodes": [2 * STEP + 5]}


def test_a_tile_with_more_labels_than_the_offset_step_is_refused():
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        tile = np.zeros((8, 8), np.uint32)
        tile[0, 0] = STEP          # one label too many for the step
        write_tile(tmp / "tile.ome.zarr", tile, "yx")
        try:
            match(tmp, "tile.ome.zarr", 0, output="tile_local_graph.json")
        except subprocess.CalledProcessError as error:
            assert "label offset step" in error.stderr
        else:
            raise AssertionError("label_matching.py accepted a label as large as the offset step")
    check_offset_step(np.array([1, STEP - 1]), STEP)  # the largest label that fits


def test_sequential_mapping_numbers_nodes_without_edges_too():
    mapping = sequential_mapping({5: 5, STEP + 2: 5}, [np.array([3, 5], np.uint64), np.array([STEP + 2], np.uint64)])
    assert mapping == {3: 1, 5: 2, STEP + 2: 2}


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_") and callable(f)]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} passed")
