#!/bin/bash

#SBATCH --job-name=bianchi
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

cd "/scratch/$USER/bianchi" # <---------- MODIFY IF NEEDED

export NF_PATH="/home/$USER/projects/nf-modules/workflows/bianchi/main.nf" # <--- MODIFY
export LIB_PATH="/home/$USER/projects/nf-modules/lib" # <--- MODIFY
export WDIR="/scratch/$USER/bianchi/work" # <------------ MODIFY TO YOUR DESIRED WORK LOCATION
export OUTDIR="/scratch/$USER/bianchi/results" # <------- MODIFY: outputs of blank output columns
export CSV_PATH="/PATH/TO/samplesheet.csv" # <----------- MODIFY
export MDL="/g/mif-hd/shared/cellpose_models/cpsam" # <--- MODIFY IF USING A DIFFERENT MODEL

nextflow run "$NF_PATH" \
    -lib "$LIB_PATH" \
    -work-dir "$WDIR" \
    --input_csv "$CSV_PATH" \
    --outdir "$OUTDIR" \
    --cellpose_model_path "$MDL" \
    -resume
