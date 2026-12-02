#!/bin/bash

#SBATCH --job-name=zarrsmith_convert
#SBATCH --partition=htc-el10
#SBATCH --mem=16G
#SBATCH --time=24:00:00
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
cd "/scratch/$USER/zarrsmith_convert" # <---------- MODIFY IF NEEDED

# Exporting these variables makes them visible to Nextflow subprocesses.
export NF_PATH="/home/$USER/projects/nf-modules/workflows/zarrsmith_convert/main.nf" # <--- MODIFY
export LIB_PATH="/home/$USER/projects/nf-modules/lib" # <--- MODIFY
export WDIR="/PATH/TO/WORK/DIRECTORY" # <---------------- MODIFY TO YOUR DESIRED WORK LOCATION
export CSV_PATH="/PATH/TO/batch.csv" # <----------------- MODIFY

nextflow run "$NF_PATH" \
    -lib "$LIB_PATH" \
    -work-dir "$WDIR" \
    --input_csv "$CSV_PATH" \
    -resume
