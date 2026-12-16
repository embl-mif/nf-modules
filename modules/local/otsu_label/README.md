# OTSU_LABEL

Uses the [ZarrSmith](https://github.com/embl-mif/zarrsmith) library: its command line (`zarrsmith threshold`).

Otsu-thresholds one channel at a chosen resolution level, labels the mask, and rebuilds the full pyramid by nearest-neighbour resizing, so label ids are consistent across levels, with `zarrsmith threshold`. Writes a `uint32` label OME-Zarr (`meta.otsu_channel` may be an index or a channel name).

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map (`id`, channel / resolution level options, output name) |
| `input_zarr` | path | Intensity OME-Zarr (e.g. the MIP) |

## Settings (`meta`)
| Key | `zarrsmith threshold` option | Description | Default |
| --- | --- | --- | --- |
| `otsu_channel` | `-c` | Channel to threshold: index or name | required |
| `otsu_resolution_level` | `-lv` | Pyramid level labelled; the other levels are this labelling resized with nearest neighbour | 0 |
| `otsu_multiplier` | `-fa` | Factor on the Otsu threshold | 1 |
| `otsu_level` | `--otsu_level` | Level the Otsu value is computed at, over the whole level; a coarser one is faster and gives nearly the same value | `otsu_resolution_level` |
| `otsu_threshold` | `--threshold` | A fixed threshold instead of Otsu x multiplier: one value, or one per timepoint (space or comma separated); not with `otsu_level` or an `otsu_multiplier` other than 1 | Otsu |
| `zarr_output` | `-z` | Output store | `<id>_otsu_labels.ome.zarr` |

The Otsu value is computed chunk by chunk, so the level is never in memory at once; only the labelling holds `otsu_resolution_level` in memory. The output's attributes record the threshold used (`zarrsmith_threshold`).

## Output
| Name | Type | Description |
| --- | --- | --- |
| `zarr` | `tuple(meta, zarr)` | Label OME-Zarr |
| `versions` | path | `versions.yml` |
