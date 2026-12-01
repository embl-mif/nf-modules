"""ilastik side of ILASTIK_ZARR, run by ilastik's own Python (not the ZarrSmith environment).

It never touches Zarr: ilastik_zarr.py (ZarrSmith) reads the tiles and writes the results, and
exchanges them with this script as .npy files.

    inspect  --project P.ilp                     -> JSON: classes, is_2d, halo
    run      --project P.ilp --jobs jobs.json    -> for every job {"input": a.npy, "output": b.npy}:
                                                    the (t, c, z, y, x) tile in, its (classes, z, y, x)
                                                    probabilities out; ilastik is started once
"""

import argparse
import json

import numpy as np

from ilp_utils import extract_ilp_classes, inspect_ilp


def inspect(project):
    is_2d, halo = inspect_ilp(project)
    print(json.dumps({"classes": extract_ilp_classes(project), "is_2d": bool(is_2d), "halo": int(halo)}))


def _to_czyx(prob, n_classes):
    """The probabilities of one tile as (classes, z, y, x), whatever axis order ilastik returned."""
    prob = np.asarray(prob)
    if prob.ndim == 5 and prob.shape[0] == 1:  # (t=1, ...)
        prob = prob[0]
    if prob.ndim != 4:
        raise ValueError(f"Expected 4 axes (classes, z, y, x) after dropping t, got shape {prob.shape}.")
    candidates = [i for i, n in enumerate(prob.shape) if n == n_classes]
    if not candidates:
        raise ValueError(f"No axis of size {n_classes} (the number of classes) in shape {prob.shape}.")
    channel_axis = candidates[-1] if prob.shape[-1] == n_classes else candidates[0]
    return np.moveaxis(prob, channel_axis, 0)


def run(project, jobs_file):
    import vigra
    from ilastik import app
    from ilastik.applets.dataSelection.opDataSelection import PreloadedArrayDatasetInfo

    jobs = json.loads(open(jobs_file).read())
    n_classes = len(extract_ilp_classes(project))

    args = app.parse_args([])
    args.headless = True
    args.project = project
    shell = app.main(args)  # started once for every tile of the task

    for job in jobs:
        tile = np.load(job["input"])
        if tile.ndim != 5:
            raise ValueError(f"{job['input']}: expected a (t, c, z, y, x) tile, got shape {tile.shape}.")
        tagged = vigra.taggedView(np.ascontiguousarray(tile), "tczyx")
        role_data = [{"Raw Data": PreloadedArrayDatasetInfo(preloaded_array=tagged)}]
        predictions = shell.workflow.batchProcessingApplet.run_export(role_data, export_to_array=True)
        np.save(job["output"], _to_czyx(predictions[0], n_classes).astype(np.float32, copy=False))
        print(f"[ilastik] {job['input']} -> {job['output']}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("mode", choices=["inspect", "run"])
    parser.add_argument("--project", required=True, help="ilastik project (.ilp)")
    parser.add_argument("--jobs", help="JSON list of {input, output} .npy paths (run)")
    args = parser.parse_args()
    if args.mode == "inspect":
        inspect(args.project)
    else:
        if not args.jobs:
            parser.error("run needs --jobs")
        run(args.project, args.jobs)


if __name__ == "__main__":
    main()
