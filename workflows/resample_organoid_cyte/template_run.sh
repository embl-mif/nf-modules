#!/bin/bash

#SBATCH --job-name=resample_organoid_cyte
#SBATCH --partition=htc-el8
#SBATCH --mem=16G
#SBATCH --time=72:00:00
#SBATCH --output=logs/%x_%j_%u.out
#SBATCH --error=logs/%x_%j_%u.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=user.name@embl.es # <---------------- MODIFY

set -euo pipefail

# Load Nextflow, and Miniforge: the conversion runs in a conda environment that Nextflow builds
# on the fly; without conda it fails with "conda: command not found".
module load Nextflow/25.10.1
module load Miniforge3/24.1.2-0

# Nextflow launch directory. Create it before submitting this script.
cd "/scratch/$USER/resample_organoid_cyte" # <---------- MODIFY IF NEEDED

# Exporting these variables makes them visible to Nextflow subprocesses.
export NF_PATH="/home/$USER/projects/nf-modules/workflows/resample_organoid_cyte/main.nf" # <--- MODIFY
export LIB_PATH="/home/$USER/projects/nf-modules/lib" # <--- MODIFY
export WDIR="/PATH/TO/WORK/DIRECTORY" # <---------------- MODIFY TO YOUR DESIRED WORK LOCATION
export CSV_PATH="/PATH/TO/batch.csv" # <----------------- MODIFY
export MDL="/g/mif-hd/shared/cellpose_models/cpsam" # <--- MODIFY IF USING A DIFFERENT MODEL

# Optional pipeline-wide parameters. Uncomment the ones you want to override.
#   --pixel_size                   new pixel size for rows without one: one value, or "Z Y X" (default: none, no resampling)
#   --outdir                       base for the default features CSV, <outdir>/measurements (default: results)
#   --resolution_level             pyramid level for tiling/segmentation when a CSV row has none (default: 0)
#   --intensity_resolution_level   pyramid level of the image used for feature extraction (default: 0)
#   --labels_resolution_level      pyramid level of the mask used for feature extraction (default: 0)
#   --max_tile_voxels              most voxels one Cellpose tile may read, halo included, for images whose CSV
#                                  row has no max_tile_voxels (default: 300000000); tile sizes, overlap and
#                                  halo are CSV columns (tile_size_x/y/z, tile_overlap, cellpose_halo)
#   --label_offset_step            label-ID offset step between tiles (default: 1000000)
#   --multicut_beta                LABEL_SOLVER edge-cut trade-off (default: 0.5)
#   --cellpose_flow3D_smooth       smoothing of the 3D Cellpose flows for rows without cellpose_flow3D_smooth (default: 1)
#   --cellpose_min_size            smallest Cellpose object in voxels for rows without cellpose_min_size (default: 15)
#   --<column>                     any other CSV column, for rows where it is blank (defaults: nextflow.config)
EXTRA_ARGS=(
    # --pixel_size "1 0.5 0.5"
    # --outdir "/scratch/$USER/resample_organoid_cyte/results"
    # --resolution_level 0
    # --intensity_resolution_level 0
    # --labels_resolution_level 0
    # --max_tile_voxels 300000000
    # --label_offset_step 1000000
    # --multicut_beta 0.5
    # --cellpose_flow3D_smooth 1
    # --cellpose_min_size 15
)

nextflow run "$NF_PATH" \
    -lib "$LIB_PATH" \
    -work-dir "$WDIR" \
    --input_csv "$CSV_PATH" \
    --cellpose_model_path "$MDL" \
    "${EXTRA_ARGS[@]}" \
    -resume
