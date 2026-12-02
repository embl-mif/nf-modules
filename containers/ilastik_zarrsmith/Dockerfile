# ilastik 1.4.2 (its own bundled Python) and ZarrSmith 0.7.0 (Python 3.12), for ILASTIK_ZARR:
# ZarrSmith reads the tiles and writes the probabilities into OME-Zarr (any NGFF version, zarr v2 or
# v3), ilastik classifies them (modules/local/ilastik_zarr/resources/usr/bin/ilastik_bridge.py).

# ---- Build arguments ----
ARG PYTHON_VERSION=3.12
ARG ZARRSMITH_VERSION=0.7.0
# The ilastik bundle comes from the image the pipeline used before (the Linux release unpacked in /opt)
ARG ILASTIK_IMAGE=docker.io/biocontainers/ilastik:1.4.2_cv1

FROM ${ILASTIK_IMAGE} AS ilastik

FROM python:${PYTHON_VERSION}-slim

ARG ZARRSMITH_VERSION

# Avoid interactive prompts
ENV DEBIAN_FRONTEND=noninteractive
ENV PIP_ROOT_USER_ACTION=ignore

# procps provides `ps`, which Nextflow needs to collect task metrics; the libraries are the system
# ones ilastik's bundled Qt and OpenGL modules load, even headless
RUN apt-get update && apt-get install -y --no-install-recommends \
    libfontconfig1 \
    libgl1 \
    libglib2.0-0 \
    libsm6 \
    libxext6 \
    libxrender1 \
    procps \
    && rm -rf /var/lib/apt/lists/*

# ilastik, with its own Python: /opt/ilastik-1.4.2-Linux/bin/python3 (and run_ilastik.sh)
COPY --from=ilastik /opt/ilastik-1.4.2-Linux /opt/ilastik-1.4.2-Linux
ENV ILASTIK_PYTHON=/opt/ilastik-1.4.2-Linux/bin/python3

# ZarrSmith (the core), on the image's Python: `python` and `zarrsmith`
RUN pip install --no-cache-dir zarrsmith==${ZARRSMITH_VERSION}

CMD ["python"]
