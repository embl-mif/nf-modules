# POPULATION_CLASSIFY

Uses the [ZarrSmith](https://github.com/embl-mif/zarrsmith) library: its Python API (in `resources/usr/bin/population_classify.py`).

Classifies the cells of one sample into populations by their mean intensity in one or more
channels, from the per-cell features CSV of `FEATURE_EXTRACTION` (usually filtered by
`FILTER`), and paints the populations into label images.

For every classified channel (its `mean_intensity_ch<i>_<name>` column):

1. **Drop** the cells whose mean is NaN in any classified channel. With the NaN-outside-the-mask
   output of `TAPENADE_INTENSITY_NORMALIZE`, these are the cells reaching outside the mask.
2. **Scale** the means per sample to [0, 1]: `(mean - min) / (p - min)`, clipped, with `p` the
   `classify_percentile_high`-th percentile (99.99 by default).
3. **Threshold** the raw means: `multiotsu` (`classify_classes` classes, 0 .. classes-1), or
   `otsu`, `triangle`, `yen`, `li` (2 classes: 0 below the threshold, 1 above).

Fewer than 3 cells, or a threshold that cannot be computed (e.g. every value equal), does not
fail the task: the summary's `status` says why, and the populations are left empty (0 in the label
images).

## Outputs

- **Per-cell CSV:** the classified cells, with every input column plus `volume_um3` (area x voxel
  volume, when labels are given), and per channel `scaled_<channel>` and `population_<channel>`.
- **Summary CSV (one row):** `dataset_id`, `status`, `n_cells_input`, `n_cells_dropped_nan`,
  `n_cells_total`, and per channel `method_`, `thresholds_` (`;`-separated), `mean_`,
  `mean_scaled_`, `norm_min_`, `norm_max_` and `prop_<channel>_class<i>`. Merge the summaries of
  all samples for the experiment-level table.
- **Settings JSON:** channels and columns, methods, thresholds, normalisation bounds, voxel size.
- **Population label images** (with labels): one `uint8` label OME-Zarr per channel,
  `<id>_population_<channel>.ome.zarr`, every cell painted with its class + 1 (0: background and
  dropped cells), on every pyramid level of the labels, with their voxel size and translation.

`<channel>` is the channel name as it appears in the column (`C1` for
`mean_intensity_ch0_C1`), or `ch<i>` for an unnamed channel.

Runs in `ghcr.io/embl-mif/zarrsmith:0.7.1` when a container engine is enabled (Apptainer on the
EMBL cluster; the image is set in `conf/modules.config`), otherwise in the conda environment of
`environment.yml` (ZarrSmith 0.7.1, the core, which brings pandas and scikit-image), the same file
as the other ZarrSmith modules.

## Input
| Name | Type | Description |
| --- | --- | --- |
| `meta` | val | Sample map, see below |
| `features_csv` | path | Per-cell features CSV |
| `labels_zarr` | path | The labels the features were measured on (staged in `labels/`), or `assets/NO_LABELS_ZARR` |

### `meta` keys
| Key | Script option | Description | Default |
| --- | --- | --- | --- |
| `id` | `--id` | Sample name | required |
| `classify_channels` | `--channels` | Channels to classify, separated by `;` or `,`: names, indices, or column names | required |
| `classify_methods` | `--methods` | `multiotsu`, `otsu`, `triangle`, `yen` or `li`: one for all, or one per channel | `multiotsu` |
| `classify_classes` | `--classes` | Classes of `multiotsu` | `3` |
| `classify_percentile_high` | `--percentile_high` | Percentile mapped to 1 by the scaling | `99.99` |
| `classify_labels_level` | `--labels_level` | Level of the labels the features were measured at (for the voxel volume) | `0` |
| `cells_output` | `--cells_output` | Per-cell CSV | `<id>_populations.csv` in the work directory |
| `summary_output` | `--summary_output` | Summary CSV | `<id>_populations_summary.csv` in the work directory |
| `settings_output` | `--settings_output` | Settings JSON | `<id>_populations_settings.json` in the work directory |
| `populations_dir` | `--populations_dir` | Directory of the population label images | the work directory |

Extra options can be passed with `ext.args`.

## Output
| Name | Type | Description |
| --- | --- | --- |
| `csv` | `tuple(meta, cells_csv, summary_csv, settings_json)` | Per-cell CSV, summary CSV, settings JSON |
| `populations` | `tuple(meta, [zarr, ...])` | Population label images (only with labels) |
| `versions` | path | `versions.yml` |

## Example

The gastruloid pipeline: C1 in 3 classes (multi-Otsu) on its smoothed copy `C1_blurred` (from
`TAPENADE_INTENSITY_NORMALIZE`, `normalize_smooth_channels: C1`), C2 in 2 (triangle), on the
filtered features and labels:

```nextflow
include { POPULATION_CLASSIFY } from '../../modules/local/population_classify/main'

classify_in = FILTER.out.zarr_csv.map { meta, labels, csv ->
    tuple(meta + [classify_channels: 'C1_blurred;C2', classify_methods: 'multiotsu;triangle',
                  cells_output: meta.populations_csv, summary_output: meta.populations_summary,
                  settings_output: meta.populations_settings, populations_dir: meta.populations_dir],
          csv, labels)
}
POPULATION_CLASSIFY(classify_in)
```
