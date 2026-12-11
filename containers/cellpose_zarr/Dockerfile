# Adapted from the cellposesam-zarr recipe by the EMBL Centre for Bioimage Analysis
# (https://git.embl.org/grp-cba/containers).

# ---- Build arguments ----
ARG PYTHON_VERSION=3.12
ARG CELLPOSE_VERSION=4.1.1
ARG ZARR_VERSION=3.1.6
ARG NUMPY_VERSION=2.4.4
# PyTorch built for CUDA 12.8: the oldest build that runs on every GPU of the cluster, Blackwell
# included (the same as modules/local/cellpose_sam_zarr_mif/environment.yml).
ARG TORCH_VERSION=2.8.0+cu128
# ZarrSmith reads the input regions and writes the label stores (cellpose_sam_zarr.py), with the
# remote extra (gs://). ZARRSMITH_REF, a ZarrSmith commit, installs that commit instead of the
# release, to test it (see containers/readme.md: images of a ZarrSmith commit).
ARG ZARRSMITH_VERSION=0.7.1
ARG ZARRSMITH_REF=""

FROM python:${PYTHON_VERSION}-slim

ARG CELLPOSE_VERSION
ARG ZARR_VERSION
ARG NUMPY_VERSION
ARG TORCH_VERSION
ARG ZARRSMITH_VERSION
ARG ZARRSMITH_REF

# Avoid interactive prompts
ENV DEBIAN_FRONTEND=noninteractive
ENV PIP_ROOT_USER_ACTION=ignore

# procps provides `ps`, which Nextflow needs to collect task metrics; git installs a ZarrSmith commit
RUN apt-get update && apt-get install -y \
    build-essential \
    git \
    libgl1 \
    procps \
    && rm -rf /var/lib/apt/lists/*

# Install Python dependencies: the same packages and versions as the module's conda environment
RUN if [ -n "$ZARRSMITH_REF" ]; then \
        zarrsmith="zarrsmith[remote] @ git+https://github.com/embl-mif/zarrsmith.git@${ZARRSMITH_REF}"; \
    else \
        zarrsmith="zarrsmith[remote]==${ZARRSMITH_VERSION}"; \
    fi && \
    pip install --no-cache-dir \
    --extra-index-url https://download.pytorch.org/whl/cu128 \
    torch==${TORCH_VERSION} \
    numpy==${NUMPY_VERSION} \
    zarr==${ZARR_VERSION} \
    "$zarrsmith" \
    "aiohttp>=3.9,<4" "requests>=2.32,<3" \
    cellpose==${CELLPOSE_VERSION}

CMD ["python"]
