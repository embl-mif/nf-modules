#!/usr/bin/env python3
"""Read an ilastik .ilp project and print its class count/names as JSON.
Run upstream of ALLOCATE to set the channels (one per class) of the probability store.
"""

import argparse
import json

import h5py


def project_classes(path):
    """The class names of the project (.ilp, an HDF5 file), in order."""
    with h5py.File(path, "r") as f:
        if "PixelClassification/LabelNames" not in f:
            raise KeyError(f"{path}: no '/PixelClassification/LabelNames' (not a pixel-classification project?).")
        return [v.decode("utf-8") if isinstance(v, bytes) else str(v) for v in f["PixelClassification/LabelNames"][()]]


def main():
    parser = argparse.ArgumentParser(description="Extract class/label info from an ilastik .ilp project.")
    parser.add_argument("--project", required=True, help="Path to Ilastik project file (.ilp)")
    args = parser.parse_args()

    classes = project_classes(args.project)
    print(json.dumps({"num_channels": len(classes), "channel_labels": classes}))


if __name__ == "__main__":
    main()
