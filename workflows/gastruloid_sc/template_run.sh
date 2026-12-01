#!/bin/bash

#SBATCH --job-name=gastruloid_sc
#SBATCH --partition=htc-el10
#SBATCH --mem=16G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x_%j_%u.out
#SBATCH --error=logs/%x_%j_%u.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=user.name@embl.es # <---------------- MODIFY

set -euo pipefail

# Load Nextflow, and Miniforge: the tapenade modules (mask, local contrast, intensity correction)
# and the conversion run in conda environments that Nextflow builds on the fly; without conda
# those tasks fail with "conda: command not found".
module load Nextflow/25.10.1
module load Miniforge3/24.1.2-0

# Nextflow launch directory (logs, .nextflow cache). Create it before submitting this script.
cd "/scratch/$USER/gastruloid_sc" # <---------- MODIFY IF NEEDED

export NF_PATH="/home/$USER/projects/nf-modules/workflows/gastruloid_sc/main.nf" # <--- MODIFY
export LIB_PATH="/home/$USER/projects/nf-modules/lib" # <--- MODIFY
export WDIR="/scratch/$USER/gastruloid_sc/work" # <---------------- MODIFY TO YOUR DESIRED WORK LOCATION
export CSV_PATH="/PATH/TO/template_samplesheet.csv" # <--- MODIFY
export OUTDIR="/PATH/TO/RESULTS" # <------------------------ MODIFY: where the merged tables of all samples go
export MDL="/g/mif-hd/shared/cellpose_models/cpsam" # <--- MODIFY IF USING A DIFFERENT MODEL

# Every CSV column can also be set for the whole run on the command line, e.g.
#   --filter_min_area 800 --classify_methods 'otsu;triangle'
nextflow run "$NF_PATH" \
    -lib "$LIB_PATH" \
    -work-dir "$WDIR" \
    --input_csv "$CSV_PATH" \
    --outdir "$OUTDIR" \
    --cellpose_model_path "$MDL" \
    -resume
