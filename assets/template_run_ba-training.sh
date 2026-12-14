#!/bin/bash
# Test run of any workflow in this repository on ba-training, without the cluster: Nextflow runs
# every task on ba-training itself (-profile ba_training, see conf/ba_training.config), spreading
# the GPU tasks over its two V100s.
#
# This is for ba-training only. On the cluster use the workflow's own template_run.sh.
#
# Copy this script to a run directory on /g/mif (not /home, which is small), edit the lines marked
# MODIFY, and run it inside tmux so that it survives a lost connection:
#   tmux new -s nf
#   bash template_run_ba-training.sh
# Leave tmux with Ctrl-b d, come back with: tmux attach -t nf

set -euo pipefail

# Nextflow 25.10.1, installed in ~/bin: /usr/sbin/nextflow on ba-training is 23.04 and cannot
# launch 25.10 (see conf/ba_training.config for the one-time setup).
export PATH="$HOME/bin:$PATH"
unset NXF_VER

# Nextflow builds the conda environments (e.g. ZARRSMITH_CONVERSION's) with the conda executable.
# `conda init` only defines a shell function, which Nextflow can't use: without this the task fails
# with "conda: command not found". condabin holds conda alone, not base's python.
export PATH="$PATH:/opt/miniconda3/condabin"

export REPO="$HOME/GitHub/nf-modules"                                     # <--- MODIFY: your clone
export WORKFLOW="organoid_cyte"                                           # <--- MODIFY: folder in workflows/
export RUN_DIR="/g/mif/common/nf-modules-ba-training-tests/$WORKFLOW"     # <--- MODIFY: launch directory
export CSV_PATH="$RUN_DIR/input.csv"                                      # <--- MODIFY
export MDL="/g/mif/common/shared/cp_models/cpsam"  # Cellpose-SAM weights, the ba-training copy

# Workflow-specific parameters: see the workflow's README and its template_run.sh, e.g.
#   endo_morph:          --merged_output_dir "$RUN_DIR/results"
#   feature_extraction:  --default_outdir "$RUN_DIR/results"
#   ilastik_simple/tile: --ilastik_project /path/to/project.ilp
#   ultrack:             --ultrack_config /path/to/config.toml
# To test the ZarrSmith commit pinned in the conda environments (scripts/pin_zarrsmith.py) without
# building images, add --zarrsmith_conda: the ZarrSmith and Cellpose steps then run in conda.
EXTRA_ARGS=(
)

# Apptainer unpacks images in these: keep them on /g/mif, /tmp and /home are small.
export APPTAINER_TMPDIR="/g/mif/common/shared/apptainer_tmp"
export APPTAINER_CACHEDIR="/g/mif/common/shared/apptainer_layers"
mkdir -p "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR"

if ! nextflow -version 2>/dev/null | grep -q 'version 25\.10'; then
    echo "Nextflow 25.10 not found on PATH (install it in ~/bin, see conf/ba_training.config)." >&2
    exit 1
fi

# The GPUs must be free: stop if anyone else is using them (rerun with FORCE=1 to start anyway;
# the GPU tasks will then wait for a GPU to become free).
nvidia-smi --query-gpu=index,name,memory.used,utilization.gpu --format=csv
if [ -n "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader)" ] && [ "${FORCE:-0}" != 1 ]; then
    echo "A GPU is in use (see above). Wait until it is free, or rerun with FORCE=1." >&2
    exit 1
fi

if [ -z "${TMUX:-}${STY:-}" ]; then
    echo "Warning: not inside tmux or screen; the run stops if the connection is lost." >&2
fi

mkdir -p "$RUN_DIR"
cd "$RUN_DIR"

nextflow run "$REPO/workflows/$WORKFLOW/main.nf" \
    -profile ba_training \
    -lib "$REPO/lib" \
    -work-dir "$RUN_DIR/work" \
    --input_csv "$CSV_PATH" \
    --outdir "$RUN_DIR/results" \
    --cellpose_model_path "$MDL" \
    "${EXTRA_ARGS[@]}" \
    -resume

# While the GPU tasks run, check from another terminal that each GPU has one: nvidia-smi
