# endo_morph

Identical to
[conv_mip_cpsam_filt_mask_cpsam](../conv_mip_cpsam_filt_mask_cpsam/README.md)
through its seven stages (convert, MIP, then the
[CELLPOSE_SAM_TWO_PASS](../../subworkflows/local/cellpose_sam_two_pass/README.md) subworkflow: seed
Cellpose-SAM, measure, filter, clean channel, final Cellpose-SAM), plus two more stages that measure
per-cell endothelial morphology and marker intensities, stripped down from
the standalone `endo_morph` scripts
(`Z:\people\gritti\projects\Candelas_Adrian\endo_morph`):

8. For every final-Cellpose-labelled cell that does not touch the image
   border, compute N nested edge-distance bands measured inward from the
   cell edge (any number of `endomorph_ring_depths`), and write them as
   a label OME-Zarr. Cells touching the image border are cut by the field of
   view and are never measured (excluded from the bands entirely). The same
   zarr also holds the gaps (cell-free, "empty" area) of the image, estimated
   from the fluorescence of `endomorph_empty_channels` with the host nuclei of
   the clean-channel zarr excluded -- never from the labels, since Cellpose can
   both miss cells and over-reach into cell-free pixels -- and the not-imaged
   area. Like the cells, gaps touching the image border are cut by the field
   of view and are excluded from the gap measurements.
9. Against that regions zarr, measure per-cell shape morphology (area,
   perimeter, aspect ratio, orientation) and the mean intensity of every
   measured channel in each band (and over the whole cell), the centroid and
   area of every gap, and write the per-image summary (cell and gap counts and
   empty-area statistics).
10. Merge the per-dataset cells, gaps and summary CSVs of all rows into one
   cells CSV, one gaps CSV and one summary CSV, saved next to the launch `.sh`
   script.

Both new stages always run at the same pyramid level as the final Cellpose
segmentation (`resolution_level`/`meta.resolution_level`), for the same
reason `features_resolution_level` is pinned to `0` for the seed labels in
`conv_mip_cpsam_filt_mask_cpsam`: `CELLPOSE_SAM` only builds pyramid
levels *from* the level it segments onward, so the final labels' own level
`0` is the only one guaranteed to share the MIP's shape.

## Algorithm

Stages 8 and 9 take the MIP (any number of channels) and the final Cellpose
label image (`0` = background, `1..N` = cells), both at the same pyramid level
and with the same Y/X size. The MIP's metadata gives the pixel size (so areas
and lengths come out in physical units, e.g. µm) and the `channel_names` that
`endomorph_empty_channels` and `endomorph_measure_channels` refer to. A Z axis,
if present, is max-projected, and the time point is selected with
`endomorph_timepoint` (default `0`).

### Bands (R1 ... RN) -- stage 8

For each cell, the distance of every pixel to the edge of *that cell's* mask is
computed (a mask pixel next to the background has distance 1). Every band
starts at the edge and goes inward to its depth, so the bands are nested. The
number of bands is the number of `endomorph_ring_depths` (default `6 9 24`,
i.e. three):

| Band | Default depth | Pixels included |
| --- | --- | --- |
| **R1** | 6 px | 0-6 px from the edge |
| **R2** | 9 px | 0-9 px from the edge (includes R1) |
| **R3** | 24 px | 0-24 px from the edge (includes R1 and R2) |
| **cell** | whole mask | all pixels of the cell |

Change the depths with `endomorph_ring_depths`. A border shared with a
neighbouring cell counts as an edge (distance is computed per cell, so the
neighbour is background for it). If a cell is thinner than a band, the band
simply covers the whole cell.

Depths are in pixels **of the analysed pyramid level**, so their physical width
changes with it: each pyramid level halves the image size and doubles the pixel
size. To keep the same physical bands at the next level, halve the depths (e.g.
`6 9 24` -> `3 4.5 12`).

The bands are written as one label image: each pixel holds the *narrowest* band
that contains it (`1` = R1, `2` = R2 outside R1, ... `N` = RN outside R(N-1)).
Anything deeper than RN, background pixels, and cells excluded for touching the
image border are `0`; the empty area is `N+1`, the not-imaged area `N+2` and the
empty area touching the image border (excluded, see below) `N+3`.

### Cells at the image border -- stage 8

Cells touching the image border are cut by the field of view: their shape is
incomplete and the image border is not a real cell edge. They are therefore
**never measured**: they are absent from `_endomorph_cells.csv`, from the mean
values of the summary and from the band label image. They still count in
`n_cells` and as covered (non-empty) area in `empty_area_pct`.

Cellpose masks often stop a few pixels before the image edge, so a cell that
is cut doesn't always reach the last pixel. A cell is therefore treated as
touching the border if its bounding box comes within `endomorph_border_margin`
pixels of any image edge (default **10 px**): a cell is measured only if there
are more than that many background pixels between it and every image edge.
Increase the margin if cut cells still show up in the bands image; decrease it
if whole cells near the edge are dropped. `0` excludes only cells that reach
the very first or last pixel. Like the band depths, the margin is in pixels of
the analysed level.

### Morphology -- stage 9

Computed for every measured cell, with scikit-image `regionprops`:

| Column | Definition |
| --- | --- |
| `area_px`, `area` | Cell area in pixels and in physical units² |
| `perimeter` | Perimeter length (scikit-image estimate) in physical units |
| `major_axis_length`, `minor_axis_length` | Axes of the ellipse with the same second moments as the cell |
| `aspect_ratio` | `major_axis_length / minor_axis_length` (1 = round) |
| `orientation_deg` | Angle of the major axis in degrees, in (-90, 90]: 0 = horizontal, 90 = vertical, positive = counter-clockwise as the image is displayed |

Perimeter and axis lengths assume square pixels (a warning is logged if the
pixel size is anisotropic, and the X size is used).

### Band intensities -- stage 9

For every measured cell, the mean raw pixel value (no background subtraction)
of each channel in `endomorph_measure_channels` (default: all) is computed in
every band and in the whole cell: `R1_<channel>_mean` ... `RN_<channel>_mean`
and `cell_<channel>_mean`. `R1_area_px` ... `RN_area_px` give the number of
pixels in each band (the mean is `NaN` for a band with no pixel). A cell counts
as measured if stage 8 painted any band pixel for it.

### Empty area (gaps) -- stage 8

The empty area is decided by the fluorescence signal alone, never by the labels. Cellpose is
not perfect in either direction: it can miss cells (unlabelled pixels that are not empty) and its
masks can cover cell-free pixels (labelled pixels that *are* empty). Both are handled correctly by
looking only at the signal. Labels are used for one thing only: to set the brightness scale of
"cell". Pixels that are zero in every channel (e.g. padding outside the acquired field) are **not
imaged** and are left out of all area percentages.

A gap is dark in **every** empty-area channel. Use the cell-body markers (e.g. VE-cadherin and
actin) as `endomorph_empty_channels`: a channel that cannot tell a gap from cytoplasm (a nuclear
stain, a dim marker) must not be in the list, because a gap has to be dark in all of them.
Blank means every MIP channel except the nuclear stain. Nuclei are dark in VE-cadherin and actin,
so they are excluded explicitly, with the nuclear channel of the **clean-channel zarr**
(`endomorph_empty_nucleus_channel`, e.g. `HOECHST_33342_clean`: the nuclear stain with the
parasite DNA removed, so only host nuclei are excluded, not parasite DNA).

1. **Nuclei.** The nuclear channel is `endomorph_empty_nucleus_channel` of the clean-channel zarr
   (blank = `auto`: the channel whose name contains `hoechst` or `dapi`, preferring `..._clean`).
   For a background-free `_clean` channel the nuclei are its non-zero pixels; for a raw nuclear
   stain, the pixels where it (smoothed) is brighter than `endomorph_empty_nucleus_factor`
   (default 8) times its image median. They are never gap, and are left out when the cell level
   is measured. The nuclear channel and its source (e.g. `HOECHST_33342` for
   `HOECHST_33342_clean`) are removed from `endomorph_empty_channels`.
2. **Smoothing, cell level and seeds.** Every empty-area channel is lightly smoothed
   (`endomorph_empty_smoothing`, default 0.3 um; more smoothing blurs a small hole into its bright
   rim). The *cell level* of a channel is a **low** percentile (`endomorph_empty_cell_percentile`,
   default 10) of the interior of the labelled cells (farther than twice the smoothing width from
   the edge of the labelled area). Using a low percentile instead of the median is the "gain":
   ordinary cytoplasm, even dim, counts as cell, and only real background stays low. A pixel
   seeds an empty region when it is darker than `endomorph_empty_seed_percentile` (default 1 %) of
   the cell pixels **in every channel at once**.
3. **Background level per channel.** The median inside the seeds. **No seed means no empty
   area**, which is what a confluent field gives. As a second guard, no gap is reported unless
   the background of the best channel is below `endomorph_empty_max_floor_ratio` (default 0.55)
   times the seed level (the darkest cell pixels), i.e. the gap is clearly darker than any cell.
   A channel with too little contrast (`endomorph_empty_min_contrast`, default 0.25, compared to
   `(cell - background) / cell`) is left out.
4. **Cell signal.** `clip((smoothed - background) / (cell - background), 0, 1)` is 0 on
   background and 1 on anything cell-like, per channel. The cell signal is the maximum over the
   channels (cytoplasm that is dim in one channel is rescued by the others) and is 1 on nuclei.
5. **Empty** = the connected regions where the cell signal is below
   `endomorph_empty_edge_threshold` (default 0.65) **that contain a core** where it is below
   `endomorph_empty_core_threshold` (default 0.2) over at least `endomorph_empty_core_min_area`
   (default 1.5 um^2): the core makes sure the region is really at background and not just dim.
   Small holes inside a gap are filled. Regions smaller than `endomorph_empty_min_area` (default
   3 um^2) are ignored. Labels are not consulted, so a cell-free hole inside a cell mask counts as
   empty. The outline of a gap hardly depends on the edge threshold (it moves less than 1 px
   between 0.5 and 0.8).
6. **Gaps at the image border.** Each connected empty region is one gap. A gap with any pixel
   within `endomorph_empty_border_margin` pixels (default **0**, i.e. touching) of the image
   edge or of the not-imaged area is cut by the field of view, like a border cell: its size and
   centroid are not real. It is written as `N+3` instead of `N+1` and is **excluded** from the
   gap measurements: it is absent from `_endomorph_gaps.csv`, from `empty_area` /
   `empty_area_pct` and from `n_gaps_analysed`. It is reported separately
   (`empty_border_area_pct`, and counted in `n_gaps`), and it still counts as cell-free: it is
   kept out of the cell bands and never counts as `undetected_cell_area_pct`.

### Gaps -- stage 9

Every gap not touching the image border (label `N+1` of the regions zarr, one connected region
per gap) is one row of `_endomorph_gaps.csv`:

| Column | Definition |
| --- | --- |
| `gap_id` | Gap number within the image (1..`n_gaps_analysed`) |
| `centroid_y_px`, `centroid_x_px` | Centroid of the gap, in pixels of the analysed level (same convention as the cells' centroid) |
| `area_px`, `area` | Gap area in pixels and in physical units² |

> **Size limit: small regions are not included in the gap percentage.** A gap is counted only if it contains a
> core at background of at least `endomorph_empty_core_min_area` (default 1.5 um^2, about 43 px at 0.186 um/px) and
> is at least `endomorph_empty_min_area` (default 3 um^2, about 87 px) in total. Smaller dark spots (single pits of a few
> pixels, very narrow slits) are **not** counted, so `empty_area_pct` is a slight underestimate. In the validation
> image (B2_F3) these spots would add roughly 195 um^2, i.e. about 0.06 percentage points (+10 % of the gap area); this is
> an upper bound (measured with an experimental finer detector that was not adopted because it can also pick up dim
> cytoplasm). The same spots are not counted in the number of gaps. Lower the two parameters above to include smaller
> gaps (at the risk of counting noise), and use the full-resolution MIP (pyramid level 0).

The summary reports these complementary percentages of the imaged area:

| Column | Meaning |
| --- | --- |
| `empty_area_pct` | No cells, from the signal, in the gaps not touching the image border. **This is the empty area** |
| `empty_border_area_pct` | No cells, in the gaps touching the image border (excluded from `empty_area_pct`) |
| `unlabelled_area_pct` | No Cellpose label (the naive definition of empty; border cells count as labelled) |
| `undetected_cell_area_pct` | Cell signal but no label: cells missed by Cellpose (all gaps, including those at the border, count as no cell signal) |
| `empty_in_cells_area_pct` | Empty (gaps not touching the border) but covered by a cell mask: segmentation over-reaching |

The last two say how well the segmentation matches the signal in each
direction. Both are usually small; a large value means the masks and the
fluorescence disagree.

| Symptom | What to change |
| --- | --- |
| A field with visible gaps reports 0 % empty | Nothing was dark in every channel at once, or the gap is not clearly darker than the cells (`endomorph_empty_max_floor_ratio`). Check that `endomorph_empty_channels` holds only cell-body markers (not a nuclear stain), and look at `empty_channel_levels` in the QC json |
| Small gaps are missed | They are below the size limit (see the note in the algorithm). Lower `endomorph_empty_smoothing` (0.25) or `endomorph_empty_min_area` / `endomorph_empty_core_min_area`; raise `endomorph_empty_core_threshold` (0.3) |
| Nuclei are marked empty | Check `empty_nucleus_channel` in the QC json (it should be e.g. `HOECHST_33342_clean`), or set `endomorph_empty_nucleus_channel`; for a raw nuclear stain, lower `endomorph_empty_nucleus_factor` if dim nuclei are still marked. Parasite DNA is removed from the `_clean` channel, so parasites can be marked empty |
| Dim cytoplasm inside cells is marked empty | Lower `endomorph_empty_core_threshold` (0.15), or restrict `endomorph_empty_channels` to the channels that fill the cell |
| Gaps look too small / too large | Raise / lower `endomorph_empty_edge_threshold` (the area changes by < 10 % between 0.5 and 0.8) |

Check `<id>_endomorph_empty_qc.json` (in the work directory of
`ENDOMORPH_REGIONS`) before trusting the numbers: `empty_channel_levels`
gives the background and cell level of every channel and which ones were used.

## Input CSV

Every column of
[conv_mip_cpsam_filt_mask_cpsam](../conv_mip_cpsam_filt_mask_cpsam/README.md#input-csv)
applies unchanged. These columns are added:

### Output columns

| CSV column | Purpose |
| --- | --- |
| `endomorph_regions_output` | Absolute path of the region-bands OME-Zarr (stage 8), or blank. Blank defaults to `<dataset_id>_endomorph_regions.ome.zarr` in the task work directory. |
| `endomorph_cells_output` | Absolute path of the per-cell CSV (stage 9: morphology + band intensities), or blank. Blank defaults to `<dataset_id>_endomorph_cells.csv` in the task work directory. |
| `endomorph_summary_output` | Absolute path of the per-image summary CSV (stage 9), or blank. Blank defaults to `<dataset_id>_endomorph_summary.csv` in the task work directory. |
| `endomorph_gaps_output` | Absolute path of the per-gap CSV (stage 9: centroid + area of every gap not touching the border), or blank. Blank defaults to `<dataset_id>_endomorph_gaps.csv` in the task work directory. |

This workflow has no `default_outdir`: every `*_output` column (these four and
all the inherited ones) is either an absolute path, which is written directly
to that location, or blank, which leaves the file in the work directory of the
process that made it (a relative path is rejected). Set absolute paths for the
outputs you want to keep. The seed and final label images are the exception: blank, they go to
`cellpose_sam_two_pass/` in the Nextflow work directory, on a filesystem every job sees, since a
MIP larger than one tile (`max_tile_voxels`) is segmented by several jobs.

### Region-bands columns (stage 8, `ENDOMORPH_REGIONS`)

| CSV column | Purpose |
| --- | --- |
| `endomorph_ring_depths` | Band depths (`R1 R2 ... RN`, any number of bands >= 1, strictly increasing), from the cell edge in pixels of the final segmentation's resolution level, separated by `;`, `,` or whitespace. All bands start at the edge, so they are nested (e.g. `6 9 24` -> R1 = 0-6px, R2 = 0-9px, R3 = 0-24px from the edge; `3 8` -> two bands). Defaults to `6 9 24`. |
| `endomorph_border_margin` | Cells with any pixel within this many pixels of the image border are considered cut by the field of view and are not measured. Defaults to `10`. |
| `endomorph_timepoint` | Time index to analyse, for both stages 8 and 9. Defaults to `0` (always `0` for MIPs). |

With `N` bands, bands and empty area are written to `endomorph_regions_output` as a
single-level OME-Zarr label image, at the resolution of the MIP: `1`..`N` =
R1..RN (each pixel holds the narrowest band containing it), `N+1` = empty
area, `N+2` = not imaged, `N+3` = empty area touching the image border
(excluded from the gap measurements), `0` = none of these (including cells
excluded for touching the border). Empty (`N+1` and `N+3`) and not-imaged
pixels overwrite the bands, so a cell pixel that is empty is not counted in
that cell's bands.
`ENDOMORPH_FEATURES` reads everything it needs, including the empty
area, from this zarr, and treats a cell as measured if it has any band pixel;
a cell with none was excluded here for touching the border.

### Channel and empty-area columns (stage 8, `ENDOMORPH_REGIONS`; the measured channels are stage 9)

Channels are given as the exact `channel_names` entry of the MIP (e.g. `Alexa_488`, no spaces or commas in the name) or its index (e.g. `0`), separated by whitespace, `,` or `;`. Nothing in the workflow assumes what a channel stains.

| CSV column | Purpose |
| --- | --- |
| `endomorph_empty_channels` | MIP channels whose signal means cells are present; a gap must be dark in all of them. Defaults to all channels except the nuclear stain; set it to the cell-body markers only (e.g. `Alexa_488 Alexa_647` for VE-cadherin and actin). |
| `endomorph_empty_nucleus_channel` | Nuclear channel of the clean-channel zarr (e.g. `HOECHST_33342_clean`): host nuclei, never gap. Blank = `auto`: the channel whose name contains `hoechst` or `dapi` (case-insensitive), preferring `..._clean`; `none` = no nucleus exclusion. It and its source channel are removed from `endomorph_empty_channels`. |
| `endomorph_measure_channels` | Stage 9: channels whose mean is computed in every band and in the whole cell. Defaults to all channels. |
| `endomorph_empty_smoothing` | Gaussian smoothing of the signal before thresholding, in physical units (e.g. um). Defaults to `0.3`. |
| `endomorph_empty_min_area` | Empty regions smaller than this (physical units^2) are ignored. Defaults to `3.0`. |
| `endomorph_empty_core_min_area` | A gap must contain a core at background of at least this area (physical units^2). Defaults to `1.5`. |
| `endomorph_empty_seed_percentile` | An empty region starts where a pixel is darker than this percentile of the cell pixels in *every* `endomorph_empty_channels` channel at once. No such pixel means no empty area (e.g. a confluent field). Defaults to `1.0`. |
| `endomorph_empty_min_contrast` | A channel contributes to the cell signal only if `(cell - background) / cell` reaches this. Defaults to `0.25`. |
| `endomorph_empty_cell_percentile` | The cell level of a channel is this percentile of the labelled-cell interior. Lower = more gain. Defaults to `10`. |
| `endomorph_empty_core_threshold` | A gap must contain a core where the normalized cell signal (0 = background, 1 = cell) is below this. Defaults to `0.2`. |
| `endomorph_empty_edge_threshold` | A gap extends to where the normalized cell signal reaches this. Defaults to `0.65`. |
| `endomorph_empty_max_floor_ratio` | No gap unless its background is below this fraction of the darkest cell pixels. Defaults to `0.55`. |
| `endomorph_empty_nucleus_factor` | A pixel is nucleus when its nuclear signal exceeds this multiple of the image median. Defaults to `8`. |
| `endomorph_empty_border_margin` | Gaps with any pixel within this many pixels of the image border (or of the not-imaged area) are cut by the field of view and excluded from the gap measurements (written as `N+3`). Defaults to `0` (touching only). |

See [Algorithm](#algorithm) for what each of these settings does. The bands
are ported unchanged from the standalone `endo_morph` scripts
(`Z:\people\gritti\projects\Candelas_Adrian\endo_morph`), only split across two
Nextflow processes and stripped of the QC histogram plot; the empty-area (gap)
estimation was revised since (light smoothing, core at background, host-nucleus
exclusion from the clean-channel zarr). The empty-area labels are part of the
regions zarr (the equivalent of `--save-regions`).

### Example

```csv
dataset_id,input,microscope,output,chunk_size,zarr_format,seed_channels,seed_diameter,filter_min_area,filter_max_area,filter_properties,cellpose_diameter,cellpose_channels,endomorph_ring_depths,endomorph_border_margin,endomorph_empty_channels,endomorph_empty_nucleus_channel,endomorph_measure_channels
sample_01,/g/mif-hd/shared/data/sample_01.ome.tiff,opera,sample_01.ome.zarr,1 1 1 512 512,2,2,30,50,5000,form_factor:0.5:,30,4;1,6 9 24,10,Alexa_488 Alexa_647,HOECHST_33342_clean,
sample_02,/g/mif-hd/shared/data/sample_02.ome.tiff,opera,sample_02.ome.zarr,,2,2,30,50,,,25,4,3 8,,0 1 3,,0 1 3
```

## Parameters

Same as
[conv_mip_cpsam_filt_mask_cpsam](../conv_mip_cpsam_filt_mask_cpsam/README.md#parameters)
-- plus one new workflow-level parameter, `--merged_output_dir` (absolute path;
defaults to the launch directory), where the merged CSVs are written.
`template_run.sh` sets it to the directory `sbatch` was run from, i.e. where
the script lives. Every other new option is a per-row CSV column above.

## Outputs

For each dataset (`<id>` = `dataset_id`), at the path given in the matching
`*_output` column, or in the work directory if it is blank:

| File | Content |
| --- | --- |
| `<id>_endomorph_regions.ome.zarr` | Region-bands + empty-area label image (stage 8; `1`..`N` = bands, `N+1` = empty, `N+2` = not imaged, `N+3` = empty touching the image border, `0` = the rest) |
| `<id>_endomorph_gaps.csv` | One row per gap not touching the image border: `dataset_id`, `gap_id`, `centroid_y_px`, `centroid_x_px`, `area_px`, `area` |
| `<id>_endomorph_cells.csv` | One row per measured cell: `dataset_id`, `label`, centroid, area, perimeter, axis lengths, `aspect_ratio`, `orientation_deg`, `R<k>_area_px` for every band, and the mean of every measured channel in every band and in the whole cell: `R<k>_<channel>_mean` and `cell_<channel>_mean` (`<channel>` = the channel name, spaces replaced by `_`) |
| `<id>_endomorph_summary.csv` | One row for the image: `dataset_id`, `n_cells` (all labelled cells, including those touching the border), `n_cells_analysed` (rows of the cells CSV), `n_gaps` (all gaps, including those touching the border), `n_gaps_analysed` (rows of the gaps CSV), `image_area`, `imaged_area`, the area statistics computed from the regions zarr (`empty_area`, `empty_area_pct`, `empty_border_area`, `empty_border_area_pct`, `unlabelled_area_pct`, `undetected_cell_area_pct`, `empty_in_cells_area_pct`), `mean_area`/`mean_aspect_ratio`/`mean_perimeter` over the measured cells, pixel size and unit, `n_regions` and `measured_channels` (channel name -> index) |

`ENDOMORPH_REGIONS` also writes `<id>_endomorph_empty_qc.json` to its work directory: the QC diagnostics of the empty-area (gap) estimation (`empty_channel_levels` = background, cell level and `floor_ratio` of every channel and whether it was used, `empty_gap_found`, `empty_n_gaps` (gaps not touching the border), `empty_n_gaps_border_excluded`, `empty_nucleus_channel`, `empty_nucleus_veto_area_pct`, `empty_threshold`, `empty_background_ratio`, `empty_seed_area_pct`, `empty_channels_used`, and the settings used). Check it before trusting the empty area of a new dataset: `empty_nucleus_channel` should be the `_clean` nuclear channel (e.g. `HOECHST_33342_clean`), and where gaps exist the `floor_ratio` of the used channels should be below about 0.55.

Once all datasets are done, three merged files are written to
`--merged_output_dir` (next to the launch `.sh` script):

| File | Content |
| --- | --- |
| `endomorph_cells_merged.csv` | All `<id>_endomorph_cells.csv` rows, told apart by `dataset_id` |
| `endomorph_gaps_merged.csv` | All `<id>_endomorph_gaps.csv` rows, told apart by `dataset_id` |
| `endomorph_summary_merged.csv` | All `<id>_endomorph_summary.csv` rows, one per dataset |

They are overwritten on every run (a `-resume` that reuses cached results
rewrites them from the same inputs).

## Running the workflow

```bash
module load Nextflow/25.10.1

nextflow run /path/to/nf-modules/workflows/endo_morph/main.nf \
    -lib /path/to/nf-modules/lib \
    --input_csv /path/to/input.csv \
    -resume
```

For batch submission, update the marked values in `template_run.sh`, create
the log directory, and submit:

```bash
mkdir -p logs
sbatch template_run.sh
```
