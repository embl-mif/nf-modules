"""ilastik side of ILASTIK_ZARR, run by ilastik's own Python (not the ZarrSmith environment).

It never touches Zarr: ilastik_zarr.py (ZarrSmith) reads the tiles and writes the results, and
exchanges them with this script as .npy files.

    run --project P.ilp --jobs jobs.json --n-classes N
        for every job {"input": a.npy, "output": b.npy}: the (t, c, z, y, x) tile in, its
        (classes, z, y, x) probabilities out; ilastik is started once. ilastik_zarr.py reads the
        classes and features of the project and passes the class count.
"""

import argparse
import json

import numpy as np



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


def run(project, jobs_file, n_classes):
    import vigra
    from ilastik import app
    from ilastik.applets.dataSelection.opDataSelection import PreloadedArrayDatasetInfo

    jobs = json.loads(open(jobs_file).read())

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
    parser.add_argument("mode", choices=["run"])
    parser.add_argument("--project", required=True, help="ilastik project (.ilp)")
    parser.add_argument("--jobs", required=True, help="JSON list of {input, output} .npy paths")
    parser.add_argument("--n-classes", type=int, required=True, help="Number of classes of the project")
    args = parser.parse_args()
    run(args.project, args.jobs, args.n_classes)


if __name__ == "__main__":
    main()
