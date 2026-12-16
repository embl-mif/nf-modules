## OME-Zarr

Target spec version 0.5 (also reads 0.4 and 0.6); RFCs: none; domain: light-sheet, confocal and HCS images converted with ZarrSmith, tiled Cellpose segmentation, ilastik and Ultrack. See `docs/agents/ome-zarr.md`.

## Nextflow code and lib/Utils.groovy

Write things the Nextflow DSL2 way first (operators, directives, `task.ext`, `file()`), then Groovy's standard library, then a function local to the `.nf` file; add to `lib/Utils.groovy` only a rule several files must share that Nextflow cannot express. Check changes for redundancy with `.claude/skills/checking-redundancy/SKILL.md`, and test changed `script:` blocks for real, not only their stubs.
