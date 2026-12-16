# Tests

Two kinds of tests, both run by the [Tests](../.github/workflows/tests.yml) action on every pull
request and push to `main`. Neither needs data, a GPU or the cluster.

| Tests | What they check | Where |
| --- | --- | --- |
| nf-test | The subworkflows and workflows, every process run as its `stub`: how many jobs each step starts, which inputs reach which step (e.g. a remote OME-Zarr goes by address, never staged), and that steps wait for the right group (the tiles of one image, one batch of timepoints). | `subworkflows/`, `workflows/` |
| Stitching | The scripts of `LOCAL_LABEL_MATCHER` and `LABEL_SOLVER` on stores of a few voxels: one graph per timepoint, objects numbered 1..N, the label offset check. | `stitching/` |

## Run them

nf-test, from the repository root, with the tools in [environment.yml](environment.yml)
(Nextflow 25.10.1, nf-test, Java 17):

```bash
conda env create -f tests/environment.yml     # once (or mamba)
conda activate nf-test
nf-test test                                  # every test
nf-test test tests/subworkflows/cellpose_sam_segmentation/main.nf.test   # one file
nf-test test --tag cellpose_sam_segmentation    # by tag
```

The stitching tests, inside the image they test (built from this repository, so a change to the
scripts is tested before the image is published):

```bash
docker build -t multicut_stitching:test containers/multicut_stitching
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD":/repo:ro -w /tmp multicut_stitching:test \
    python /repo/tests/stitching/test_label_stitching.py
```

## How the stub tests work

`nf-test.config` runs every test with [tests/nextflow.config](nextflow.config): processes run their
`stub:` block on this computer, without containers or conda, whatever the workflow's own
`nextflow.config` sets up for the cluster.

- Every process a test reaches needs a `stub:` that writes the outputs the next step expects.
- `TILE_CONSTRUCTOR`'s stub plans `params.stub_tiles` tiles in a row along x (default 1), each with
  its right neighbour, and reports `params.stub_size_t` timepoints (default 0: no t axis).
- `ORGANOIDCYTE_FEATURE_EXTRACTION`'s stub writes a CSV naming the image it measured, so a test can
  check which image (or remote address) reached it.
- Workflow tests (`nextflow_pipeline`) pass `-lib` themselves: nf-test adds `lib/` only to
  subworkflow tests.
- [data/image.ome.zarr](data/image.ome.zarr) is an empty OME-Zarr group, a local input to stage.

Add a test with each change to a subworkflow or workflow, and a stub to each new module.
