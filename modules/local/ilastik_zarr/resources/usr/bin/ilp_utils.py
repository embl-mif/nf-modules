"""Shared helpers for reading Ilastik .ilp project files."""

import math
import os

import numpy as np
import h5py


def extract_ilp_classes(ilp_path: str):
    """get class names out of the .ilp file. number of classes/labels = number of output channels."""
    if not os.path.exists(ilp_path):
        raise FileNotFoundError(f"Ilastik project file not found: {ilp_path}")

    with h5py.File(ilp_path, "r") as f:
        if "PixelClassification/LabelNames" not in f:
            raise KeyError("Could not find '/PixelClassification/LabelNames' in the .ilp file.")

        raw_labels = f["PixelClassification/LabelNames"][()]
        return [l.decode("utf-8") if isinstance(l, bytes) else str(l) for l in raw_labels]


#: How far a feature reaches, in units of its sigma, beyond a plain Gaussian. The structure tensor
#: smooths the gradient products again with an outer scale of about half its sigma, so it reaches
#: about 1.5 sigma; the others (Gaussian, Laplacian, gradient magnitude, difference of Gaussians,
#: Hessian eigenvalues) reach 1 sigma.
FEATURE_REACH = {"StructureTensorEigenvalues": 1.5}


def _ilp_max_sigma(f: h5py.File) -> float:
    """The largest effective sigma over the enabled features (each scale times the feature's reach,
    see FEATURE_REACH). Falls back to 1.6 if nothing is set."""
    if "FeatureSelections/Scales" not in f or "FeatureSelections/SelectionMatrix" not in f:
        return 1.6

    scales = np.asarray(f["FeatureSelections/Scales"][()], dtype=float).ravel()
    matrix = np.asarray(f["FeatureSelections/SelectionMatrix"][()])

    if matrix.size == 0 or not np.any(matrix):
        return 1.6

    feature_ids = []
    if "FeatureSelections/FeatureIds" in f:
        feature_ids = [v.decode("utf-8") if isinstance(v, bytes) else str(v)
                       for v in np.asarray(f["FeatureSelections/FeatureIds"][()]).ravel()]
    if matrix.ndim != 2 or len(feature_ids) != matrix.shape[0]:  # unknown layout: every feature as a Gaussian
        active = np.where(np.asarray(matrix).reshape(-1, len(scales)).any(axis=0))[0]
        return float(np.max(scales[active])) if len(active) else 1.6

    effective = [scales[j] * FEATURE_REACH.get(feature, 1.0)
                 for i, feature in enumerate(feature_ids) for j in np.where(matrix[i])[0]]
    return float(max(effective)) if effective else 1.6


def inspect_ilp(project_path: str):
    """check if the project is 2D or 3D, and work out a halo size from the feature sigmas."""
    with h5py.File(project_path, "r") as f:
        is_2d = False
        if "FeatureSelections/ComputeIn2d" in f:
            val = f["FeatureSelections/ComputeIn2d"][()]
            is_2d = bool(np.any(val))

        max_sigma = _ilp_max_sigma(f)
        recommended_halo = int(math.ceil(3.5 * max_sigma))

    return is_2d, recommended_halo
