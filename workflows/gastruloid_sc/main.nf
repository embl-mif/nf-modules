#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// Single-cell analysis of gastruloids: CZI -> OME-Zarr, chromatic shift, isotropic resampling,
// tissue mask, local contrast, tiled 3D Cellpose-SAM, intensity correction along z, per-cell
// features, size filter, population classification and medial-sheet shape; the per-sample
// summaries are merged into experiment-level tables at the end. See README.md.

include { ZARRSMITH_CONVERSION         } from '../../modules/local/zarrsmith_conversion/main'
include { ZARRSMITH_CHROMATIC_SHIFT    } from '../../modules/local/zarrsmith_chromatic_shift/main'
include { ZARRSMITH_RESAMPLE           } from '../../modules/local/zarrsmith_resample/main'
include { TAPENADE_MASK                } from '../../modules/local/tapenade_mask/main'
include { TAPENADE_LOCAL_CONTRAST      } from '../../modules/local/tapenade_local_contrast/main'
include { TILED_CELLPOSE_SAM_ZARR      } from '../../subworkflows/local/tiled_cellpose_sam_zarr/main'
include { TAPENADE_INTENSITY_NORMALIZE } from '../../modules/local/tapenade_intensity_normalize/main'
include { ZARRSMITH_FEATURE_EXTRACTION } from '../../modules/local/zarrsmith_feature_extraction/main'
include { ZARRSMITH_FILTER             } from '../../modules/local/zarrsmith_filter/main'
include { POPULATION_CLASSIFY          } from '../../modules/local/population_classify/main'
include { MEDIAL_SHEET_SHAPE           } from '../../modules/local/medial_sheet_shape/main'

workflow {
    def repoRootDir  = workflow.projectDir.getParent().getParent()
    def noLabelsZarr = file("${repoRootDir}/assets/NO_LABELS_ZARR")
    def outdir       = file(params.outdir).toString()

    // ---------------------------------------------------------------------------------------
    // Settings: the CSV cell, else --<column> (nextflow.config), else null (the module default)
    // ---------------------------------------------------------------------------------------
    def text = { value -> Utils.normalizeOptionalText(value) }
    def setting = { Map row, String key ->
        text(row[key]) ?: (params.containsKey(key) ? text(params[key]) : null)
    }
    def intSetting   = { Map row, String key -> Utils.parseOptionalInt(setting(row, key), key) }
    def floatSetting = { Map row, String key -> Utils.parseOptionalFloat(setting(row, key), key) }
    def boolSetting  = { Map row, String key ->
        def value = setting(row, key)
        value == null ? null : (value.toLowerCase() in ['true', '1', 'yes', 'y'])
    }
    // An output column: an absolute path, or blank for <outdir>/<subdir>/<file name>.
    def outputPath = { Map row, String column, String subdir, String fileName ->
        Utils.resolveOutput(row, column, "${outdir}/${subdir}/${fileName}".toString(), row.id)
    }
    // [meta, path, ...] -> [meta.id, path, ...], to join the outputs of the steps by sample.
    def byId = { ch -> ch.map { items -> [items[0].id] + items.subList(1, items.size()) } }

    // Channel names of an OME-Zarr image (its omero labels), read once the store exists.
    def channelNames = { zarrPath ->
        def root  = file(zarrPath.toString())
        def json  = new groovy.json.JsonSlurper()
        def attrs = root.resolve('zarr.json').exists()
            ? (json.parse(root.resolve('zarr.json').toFile()).attributes ?: [:])
            : (root.resolve('.zattrs').exists() ? json.parse(root.resolve('.zattrs').toFile()) : [:])
        def omero = attrs.ome?.omero ?: attrs.omero
        (omero?.channels ?: []).collect { it.label?.toString() }
    }
    // Channels given by name or index ("DAPI_enhanced", "4;0") as indices ("4"), for Cellpose.
    def channelIndices = { String spec, zarrPath, String id ->
        def names = channelNames(zarrPath)
        spec.split(/[;,]/).collect { it.trim() }.findAll { it }.collect { token ->
            if (token ==~ /\d+/) {
                return token
            }
            def index = names.indexOf(token)
            if (index < 0) {
                error "${id}: no channel '${token}' in ${zarrPath} (channels: ${names})"
            }
            index.toString()
        }.join(';')
    }

    // ---------------------------------------------------------------------------------------
    // Input CSV: one row per dataset (one CZI scene)
    // ---------------------------------------------------------------------------------------
    def rowIndex = new java.util.concurrent.atomic.AtomicInteger(0)
    ch_input = Channel
        .fromPath(params.input_csv, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            def index = rowIndex.getAndIncrement()
            def input = file(Utils.requireColumnValue(row, 'input'), checkIfExists: true)
            def id    = text(row.dataset_id) ?: "${input.simpleName}_${index + 1}".toString()
            tuple(id, row + [id: id], input)
        }
    ch_rows = ch_input.map { id, row, input -> tuple(id, row) }

    // ---------------------------------------------------------------------------------------
    // 1. Conversion to OME-Zarr
    // ---------------------------------------------------------------------------------------
    def conversionColumns = ['microscope', 'scene_index', 'channel_names', 'channel_colors', 'chunk_size',
                             'max_size(MB)', 'zarr_format', 'num_levels', 'downscale_factor', 'subset',
                             'shards', 'shard_target_mb', 'shard_exclude_axes', 'num_workers', 'drop_singleton']
    def conversionMeta = { Map row ->
        [id: row.id, zarr_output: outputPath(row, 'output', 'zarr', "${row.id}.ome.zarr")] +
            conversionColumns.collectEntries { key -> [(key): setting(row, key)] }.findAll { key, value -> value != null }
    }

    ZARRSMITH_CONVERSION(ch_input.map { id, row, input -> tuple(conversionMeta(row), input) })

    // ---------------------------------------------------------------------------------------
    // 2. Chromatic shift correction along z (optional: chromatic_shift)
    // ---------------------------------------------------------------------------------------
    def chromaticMeta = { Map row ->
        [
            id                         : row.id,
            zarr_output                : outputPath(row, 'chromatic_output', 'zarr', "${row.id}_csc.ome.zarr"),
            report_output              : outputPath(row, 'chromatic_report', 'zarr', "${row.id}_chromatic_shift.json"),
            chromatic_reference_channel: setting(row, 'chromatic_reference_channel'),
            chromatic_shifts           : setting(row, 'chromatic_shifts'),
            chromatic_max_shift        : floatSetting(row, 'chromatic_max_shift'),
            chromatic_extent           : setting(row, 'chromatic_extent'),
            chromatic_order            : intSetting(row, 'chromatic_order'),
            chromatic_timepoint        : intSetting(row, 'chromatic_timepoint'),
            chromatic_fail_on_warning  : boolSetting(row, 'chromatic_fail_on_warning'),
        ]
    }

    ch_converted = byId(ZARRSMITH_CONVERSION.out.zarr)
        .join(ch_rows)
        .branch { id, zarr, row ->
            shift: boolSetting(row, 'chromatic_shift')
            as_is: true
        }

    ZARRSMITH_CHROMATIC_SHIFT(ch_converted.shift.map { id, zarr, row -> tuple(chromaticMeta(row), zarr) })

    ch_shifted = byId(ZARRSMITH_CHROMATIC_SHIFT.out.zarr)
        .mix(ch_converted.as_is.map { id, zarr, row -> tuple(id, zarr) })

    // ---------------------------------------------------------------------------------------
    // 3. Resampling to isotropic voxels (skipped when pixel_size is none)
    // ---------------------------------------------------------------------------------------
    def resampleMeta = { Map row ->
        [
            id         : row.id,
            zarr_output: outputPath(row, 'resampled_output', 'zarr', "${row.id}_resampled.ome.zarr"),
            pixel_size : setting(row, 'pixel_size'),
            fast       : boolSetting(row, 'resample_fast'),
        ]
    }

    ch_to_resample = ch_shifted
        .join(ch_rows)
        .branch { id, zarr, row ->
            def pixelSize = setting(row, 'pixel_size')
            resample: pixelSize && pixelSize.toLowerCase() != 'none'
            as_is: true
        }

    ZARRSMITH_RESAMPLE(ch_to_resample.resample.map { id, zarr, row -> tuple(resampleMeta(row), zarr) })

    // The image every later step reads: resampled (or shifted, or converted).
    ch_images = byId(ZARRSMITH_RESAMPLE.out.zarr)
        .mix(ch_to_resample.as_is.map { id, zarr, row -> tuple(id, zarr) })

    // ---------------------------------------------------------------------------------------
    // 4. Tissue mask
    // ---------------------------------------------------------------------------------------
    def maskMeta = { Map row ->
        [
            id                   : row.id,
            zarr_output          : outputPath(row, 'mask_output', 'masks', "${row.id}_mask.ome.zarr"),
            mask_channel         : setting(row, 'mask_channel'),
            mask_resolution_level: intSetting(row, 'mask_resolution_level'),
            mask_method          : setting(row, 'mask_method'),
            mask_sigma_blur      : floatSetting(row, 'mask_sigma_blur'),
            mask_threshold_factor: floatSetting(row, 'mask_threshold_factor'),
            mask_threshold_value : floatSetting(row, 'mask_threshold_value'),
            mask_post_processing : setting(row, 'mask_post_processing'),
            mask_keep_largest_cc : boolSetting(row, 'mask_keep_largest_cc'),
            mask_registered_image: boolSetting(row, 'mask_registered_image'),
            mask_n_erosion_steps : intSetting(row, 'mask_n_erosion_steps'),
        ]
    }

    TAPENADE_MASK(ch_images.join(ch_rows).map { id, image, row -> tuple(maskMeta(row), image) })

    ch_mask = byId(TAPENADE_MASK.out.zarr)

    // ---------------------------------------------------------------------------------------
    // 5. Local contrast enhancement (extra channel, e.g. DAPI_enhanced)
    // ---------------------------------------------------------------------------------------
    def contrastMeta = { Map row ->
        [
            id                       : row.id,
            zarr_output              : outputPath(row, 'enhanced_output', 'zarr', "${row.id}_enhanced.ome.zarr"),
            contrast_channel         : setting(row, 'contrast_channel'),
            contrast_resolution_level: intSetting(row, 'contrast_resolution_level'),
            contrast_box_size        : intSetting(row, 'contrast_box_size'),
            contrast_perc_low        : floatSetting(row, 'contrast_perc_low'),
            contrast_perc_high       : floatSetting(row, 'contrast_perc_high'),
            contrast_suffix          : setting(row, 'contrast_suffix'),
        ]
    }

    TAPENADE_LOCAL_CONTRAST(
        ch_images.join(ch_mask).join(ch_rows).map { id, image, mask, row -> tuple(contrastMeta(row), image, mask) }
    )

    ch_enhanced = byId(TAPENADE_LOCAL_CONTRAST.out.zarr)

    // ---------------------------------------------------------------------------------------
    // 6. Tiled 3D Cellpose-SAM on the enhanced channel
    // ---------------------------------------------------------------------------------------
    def cellposeMeta = { Map row, enhanced ->
        // Default: the channel the contrast step added (<contrast_channel><contrast_suffix>).
        def channels = setting(row, 'cellpose_channels') ?:
            "${setting(row, 'contrast_channel') ?: 'DAPI'}${setting(row, 'contrast_suffix') ?: '_enhanced'}".toString()
        def physical = boolSetting(row, 'use_physical_units') ?: false
        def halo     = floatSetting(row, 'cellpose_halo')
        [
            id                   : row.id,
            labels_output        : outputPath(row, 'labels_output', 'labels', "${row.id}_labels.ome.zarr"),
            resolution_level     : intSetting(row, 'resolution_level') ?: 0,
            use_physical_units   : physical,
            tile_size_x          : Utils.parseTileSize(setting(row, 'tile_size_x'), physical, 'tile_size_x'),
            tile_size_y          : Utils.parseTileSize(setting(row, 'tile_size_y'), physical, 'tile_size_y'),
            tile_size_z          : Utils.parseTileSize(setting(row, 'tile_size_z'), physical, 'tile_size_z'),
            tile_overlap         : floatSetting(row, 'tile_overlap'),
            max_tile_voxels      : setting(row, 'max_tile_voxels'),
            segmentation_channels: channelIndices(channels, enhanced, row.id),
            do_3D                : boolSetting(row, 'cellpose_do_3D') ?: false,
            diameter             : intSetting(row, 'cellpose_diameter'),
            niter                : intSetting(row, 'cellpose_niter'),
            flow_threshold       : floatSetting(row, 'cellpose_flow_threshold'),
            cellprob_threshold   : floatSetting(row, 'cellpose_cellprob_threshold'),
            flow3D_smooth        : floatSetting(row, 'cellpose_flow3D_smooth'),
            halo                 : halo != null ? halo : 20.0,
        ]
    }

    TILED_CELLPOSE_SAM_ZARR(
        ch_enhanced.join(ch_rows).map { id, enhanced, row -> tuple(cellposeMeta(row, enhanced), enhanced) },
        params.label_offset_step ?: 100000,
        params.multicut_beta ?: 0.5,
    )

    ch_labels = byId(TILED_CELLPOSE_SAM_ZARR.out.labels)

    // ---------------------------------------------------------------------------------------
    // 7. Intensity correction along z (+ smoothed channels, e.g. C1_blurred)
    // ---------------------------------------------------------------------------------------
    def normalizeMeta = { Map row ->
        [
            id                         : row.id,
            zarr_output                : outputPath(row, 'normalized_output', 'zarr', "${row.id}_normalized.ome.zarr"),
            normalize_reference_channel: setting(row, 'normalize_reference_channel'),
            normalize_channels         : setting(row, 'normalize_channels'),
            normalize_wavelengths      : setting(row, 'normalize_wavelengths'),
            normalize_resolution_level : intSetting(row, 'normalize_resolution_level'),
            normalize_sigma            : floatSetting(row, 'normalize_sigma'),
            normalize_width            : intSetting(row, 'normalize_width'),
            normalize_smooth_channels  : setting(row, 'normalize_smooth_channels'),
            normalize_smooth_sigma     : floatSetting(row, 'normalize_smooth_sigma'),
            normalize_smooth_suffix    : setting(row, 'normalize_smooth_suffix'),
        ]
    }

    TAPENADE_INTENSITY_NORMALIZE(
        ch_images.join(ch_mask).join(ch_labels).join(ch_rows).map { id, image, mask, labels, row ->
            def useLabels = boolSetting(row, 'normalize_use_labels')
            tuple(normalizeMeta(row), image, mask, useLabels == false ? noLabelsZarr : labels)
        }
    )

    ch_normalized = byId(TAPENADE_INTENSITY_NORMALIZE.out.zarr)

    // ---------------------------------------------------------------------------------------
    // 8. Per-cell features on the corrected image
    // ---------------------------------------------------------------------------------------
    def featuresMeta = { Map row ->
        [
            id                                 : row.id,
            csv_output                         : outputPath(row, 'features_output', 'measurements', "${row.id}_features.csv"),
            // Level 0 of the labels is level resolution_level of the image (the segmented level).
            features_intensity_resolution_level: intSetting(row, 'resolution_level') ?: 0,
            features_labels_resolution_level   : 0,
            features_channels                  : setting(row, 'features_channels'),
            features_extra_properties          : setting(row, 'features_extra_properties'),
            features_extra_intensity_properties: setting(row, 'features_extra_intensity_properties'),
        ]
    }

    ZARRSMITH_FEATURE_EXTRACTION(
        ch_normalized.join(ch_labels).join(ch_rows).map { id, normalized, labels, row ->
            tuple(featuresMeta(row), normalized, labels)
        }
    )

    // ---------------------------------------------------------------------------------------
    // 9. Size filter (cells renumbered 1..N in labels and table)
    // ---------------------------------------------------------------------------------------
    def filterMeta = { Map row ->
        [
            id               : row.id,
            zarr_output      : outputPath(row, 'filtered_labels_output', 'labels', "${row.id}_filtered_labels.ome.zarr"),
            csv_output       : outputPath(row, 'filtered_features_output', 'measurements', "${row.id}_filtered_features.csv"),
            filter_min_area  : floatSetting(row, 'filter_min_area'),
            filter_max_area  : floatSetting(row, 'filter_max_area'),
            filter_properties: setting(row, 'filter_properties'),
        ]
    }

    ZARRSMITH_FILTER(
        ch_labels.join(byId(ZARRSMITH_FEATURE_EXTRACTION.out.csv)).join(ch_rows).map { id, labels, csv, row ->
            tuple(filterMeta(row), labels, csv)
        }
    )

    // ---------------------------------------------------------------------------------------
    // 10. Population classification
    // ---------------------------------------------------------------------------------------
    def classifyMeta = { Map row ->
        [
            id                      : row.id,
            cells_output            : outputPath(row, 'populations_output', 'populations', "${row.id}_populations.csv"),
            summary_output          : outputPath(row, 'populations_summary_output', 'populations', "${row.id}_populations_summary.csv"),
            settings_output         : outputPath(row, 'populations_settings_output', 'populations', "${row.id}_populations_settings.json"),
            populations_dir         : Utils.resolveOutput(row, 'populations_dir', "${outdir}/populations".toString(), row.id),
            classify_channels       : setting(row, 'classify_channels'),
            classify_methods        : setting(row, 'classify_methods'),
            classify_classes        : intSetting(row, 'classify_classes'),
            classify_percentile_high: floatSetting(row, 'classify_percentile_high'),
            classify_labels_level   : 0,
        ]
    }

    POPULATION_CLASSIFY(
        byId(ZARRSMITH_FILTER.out.zarr_csv).join(ch_rows).map { id, filtered_labels, filtered_csv, row ->
            tuple(classifyMeta(row), filtered_csv, filtered_labels)
        }
    )

    // ---------------------------------------------------------------------------------------
    // 11. Medial-sheet shape of the tissue mask
    // ---------------------------------------------------------------------------------------
    def medialMeta = { Map row ->
        [
            id                           : row.id,
            csv_output                   : outputPath(row, 'medial_sheet_output', 'shape', "${row.id}_medial_sheet.csv"),
            medial_resolution_level      : intSetting(row, 'medial_resolution_level'),
            medial_smooth                : boolSetting(row, 'medial_smooth'),
            medial_smooth_sigma          : floatSetting(row, 'medial_smooth_sigma'),
            medial_smooth_threshold      : floatSetting(row, 'medial_smooth_threshold'),
            medial_half_thickness        : floatSetting(row, 'medial_half_thickness'),
            medial_grid_resolution       : floatSetting(row, 'medial_grid_resolution'),
            medial_pc3_line_step         : floatSetting(row, 'medial_pc3_line_step'),
            medial_footprint_closing_size: intSetting(row, 'medial_footprint_closing_size'),
            medial_fill_footprint_holes  : boolSetting(row, 'medial_fill_footprint_holes'),
        ]
    }

    MEDIAL_SHEET_SHAPE(ch_mask.join(ch_rows).map { id, mask, row -> tuple(medialMeta(row), mask) })

    // ---------------------------------------------------------------------------------------
    // 12. Experiment-level tables: the per-sample CSVs merged, every column of any sample kept
    // ---------------------------------------------------------------------------------------
    def csvCell = { value ->
        def s = value == null ? '' : value.toString()
        (s.contains(',') || s.contains('"') || s.contains('\n')) ? '"' + s.replace('"', '""') + '"' : s
    }
    def mergeCsv = { ch, String destination ->
        ch.splitCsv(header: true)
            .toList()
            .filter { rows -> !rows.isEmpty() }
            .map { rows ->
                def columns = new LinkedHashSet()
                rows.each { columns.addAll(it.keySet()) }
                def sorted = rows.sort { a, b ->
                    (a.dataset_id <=> b.dataset_id) ?: ((a.timepoint ?: '0') as int) <=> ((b.timepoint ?: '0') as int)
                }
                def out = file(destination)
                out.parent.mkdirs()
                out.text = ([columns.collect { csvCell(it) }.join(',')] +
                            sorted.collect { r -> columns.collect { csvCell(r[it]) }.join(',') }).join('\n') + '\n'
                out
            }
    }

    def mergedPopulations = params.merged_populations_summary ?: "${outdir}/populations_summary_all_samples.csv"
    def mergedMedialSheet = params.merged_medial_sheet ?: "${outdir}/medial_sheet_all_samples.csv"

    mergeCsv(POPULATION_CLASSIFY.out.csv.map { meta, cells, summary, settings -> summary }, mergedPopulations.toString())
        .view { path -> "[gastruloid_sc] population summaries of all samples: ${path}" }
    mergeCsv(MEDIAL_SHEET_SHAPE.out.csv.map { meta, csv -> csv }, mergedMedialSheet.toString())
        .view { path -> "[gastruloid_sc] medial-sheet measurements of all samples: ${path}" }
}
