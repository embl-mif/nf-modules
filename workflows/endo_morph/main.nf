#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { CONVERSION                    } from '../../modules/local/conversion/main'
include { MIP                           } from '../../modules/local/mip/main'
include { CELLPOSE_SAM_TWO_PASS         } from '../../subworkflows/local/cellpose_sam_two_pass/main'
include { ENDOMORPH_REGIONS             } from '../../modules/local/endomorph_regions/main'
include { ENDOMORPH_FEATURES            } from '../../modules/local/endomorph_features/main'
include { ENDOMORPH_MERGE               } from '../../modules/local/endomorph_merge/main'

workflow {
    def repoRootDir = workflow.projectDir.getParent().getParent()

    def resolveIntermediate = { row, String column, String datasetId ->
        Utils.normalizeOptionalText(row[column])
            ? Utils.resolveOutput(row, column, null, datasetId)
            : null
    }

    def noImageSentinel = file("${repoRootDir}/assets/NO_FILE")

    def row_index = new java.util.concurrent.atomic.AtomicInteger(0)

    zarrsmith_inputs_ch = Channel
        .fromPath(params.input_csv, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            def index = row_index.getAndIncrement()
            // A remote OME-Zarr (https://, s3://, gs://) is not converted: read in place.
            def remote_input = Utils.remoteInput(row.input)
            def input_dataset = remote_input ?: file(row.input, checkIfExists: true)
            def input_name = remote_input ? Utils.remoteName(remote_input) : input_dataset.simpleName

            def dataset_id = (Utils.normalizeOptionalText(row.dataset_id) ?: "${input_name}_${index + 1}").toString()

            def meta = row + [
                id                       : dataset_id,
                zarr_output              : resolveIntermediate(row, 'output', dataset_id),
                mip_output               : resolveIntermediate(row, 'mip_output', dataset_id),
                seed_output              : resolveIntermediate(row, 'seed_output', dataset_id),
                features_output          : resolveIntermediate(row, 'features_output', dataset_id),
                filter_output            : resolveIntermediate(row, 'filter_output', dataset_id),
                filter_csv_output        : resolveIntermediate(row, 'filter_csv_output', dataset_id),
                clean_output             : resolveIntermediate(row, 'clean_output', dataset_id),
                labels_output            : resolveIntermediate(row, 'labels_output', dataset_id),
                endomorph_regions_output : resolveIntermediate(row, 'endomorph_regions_output', dataset_id),
                endomorph_cells_output   : resolveIntermediate(row, 'endomorph_cells_output', dataset_id),
                endomorph_summary_output : resolveIntermediate(row, 'endomorph_summary_output', dataset_id),
                endomorph_gaps_output    : resolveIntermediate(row, 'endomorph_gaps_output', dataset_id),
            ]

            tuple(meta + [remote_input: remote_input != null], input_dataset)
        }
        .branch { meta, _input ->
            remote: meta.remote_input
            local: true
        }

    CONVERSION(zarrsmith_inputs_ch.local)

    // the converted images, and the remote ones as they are (addresses, read in place)
    ch_images = CONVERSION.out.zarr.mix(zarrsmith_inputs_ch.remote)

    def endomorphIntensityLevel = { m ->
        def level = Utils.parseOptionalInt(m.resolution_level, 'resolution_level')
        level != null ? level : (params.resolution_level != null ? params.resolution_level as int : 0)
    }

    def endomorphRingDepths = { m ->
        Utils.normalizeOptionalText(m.endomorph_ring_depths) ?: '6 9 24'
    }

    def endomorphTimepoint = { m ->
        def timepoint = Utils.parseOptionalInt(m.endomorph_timepoint, 'endomorph_timepoint')
        timepoint != null ? timepoint : 0
    }

    def floatOr = { m, String column, float fallback ->
        def value = Utils.parseOptionalFloat(m[column], column)
        value != null ? value : fallback
    }

    def regionsMeta = { m ->
        def border_margin = Utils.parseOptionalInt(m.endomorph_border_margin, 'endomorph_border_margin')
        def empty_border_margin = Utils.parseOptionalInt(m.endomorph_empty_border_margin, 'endomorph_empty_border_margin')
        [
            id                                  : m.id,
            zarr_output                         : m.endomorph_regions_output,
            endomorph_ring_depths               : endomorphRingDepths(m),
            endomorph_border_margin             : border_margin != null ? border_margin : 10,
            endomorph_empty_border_margin       : empty_border_margin != null ? empty_border_margin : 0,
            endomorph_timepoint                 : endomorphTimepoint(m),
            endomorph_intensity_resolution_level: endomorphIntensityLevel(m),
            endomorph_labels_resolution_level   : 0,
            endomorph_empty_channels            : Utils.normalizeOptionalText(m.endomorph_empty_channels),
            endomorph_empty_nucleus_channel     : Utils.normalizeOptionalText(m.endomorph_empty_nucleus_channel),
            endomorph_empty_nucleus_factor      : floatOr(m, 'endomorph_empty_nucleus_factor', 8.0f),
            endomorph_empty_smoothing           : floatOr(m, 'endomorph_empty_smoothing', 0.3f),
            endomorph_empty_min_area            : floatOr(m, 'endomorph_empty_min_area', 3.0f),
            endomorph_empty_core_min_area       : floatOr(m, 'endomorph_empty_core_min_area', 1.5f),
            endomorph_empty_cell_percentile     : floatOr(m, 'endomorph_empty_cell_percentile', 10.0f),
            endomorph_empty_core_threshold      : floatOr(m, 'endomorph_empty_core_threshold', 0.2f),
            endomorph_empty_edge_threshold      : floatOr(m, 'endomorph_empty_edge_threshold', 0.65f),
            endomorph_empty_max_floor_ratio     : floatOr(m, 'endomorph_empty_max_floor_ratio', 0.55f),
            endomorph_empty_seed_percentile     : floatOr(m, 'endomorph_empty_seed_percentile', 1.0f),
            endomorph_empty_min_contrast        : floatOr(m, 'endomorph_empty_min_contrast', 0.25f),
        ]
    }

    def endomorphFeaturesMeta = { m ->
        [
            id                                  : m.id,
            csv_output                          : m.endomorph_cells_output,
            summary_csv_output                  : m.endomorph_summary_output,
            gaps_csv_output                     : m.endomorph_gaps_output,
            endomorph_ring_depths               : endomorphRingDepths(m),
            endomorph_timepoint                 : endomorphTimepoint(m),
            endomorph_intensity_resolution_level: endomorphIntensityLevel(m),
            endomorph_labels_resolution_level   : 0,
            endomorph_measure_channels          : Utils.normalizeOptionalText(m.endomorph_measure_channels),
        ]
    }

    MIP(
        ch_images.map { meta, zarr_path ->
            def (local_image, image_uri) = Utils.splitImageInput(zarr_path, noImageSentinel)
            tuple(meta + [zarr_output: meta.mip_output, input_uri: image_uri], local_image)
        }
    )

    ch_mip = MIP.out.zarr

    // Seed segmentation, measured and filtered, the channel cleaned to the kept seeds, final segmentation
    CELLPOSE_SAM_TWO_PASS(ch_mip, params.label_offset_step, params.multicut_beta ?: 0.5)

    ch_final_labels = CELLPOSE_SAM_TWO_PASS.out.labels.map { meta, labels -> tuple(meta.id, labels) }

    ch_regions_inputs = ch_mip
        .map { meta, mip -> tuple(meta.id, regionsMeta(meta), mip) }
        .join(ch_final_labels)
        .join(CELLPOSE_SAM_TWO_PASS.out.clean.map { meta, clean -> tuple(meta.id, clean) })
        .map { id, regions_meta, mip, labels, clean -> tuple(regions_meta, labels, mip, clean) }

    ENDOMORPH_REGIONS(ch_regions_inputs)

    ch_endomorph_inputs = ch_mip
        .map { meta, mip -> tuple(meta.id, endomorphFeaturesMeta(meta), mip) }
        .join(ch_final_labels)
        .join(ENDOMORPH_REGIONS.out.zarr.map { meta, regions -> tuple(meta.id, regions) })
        .map { id, features_meta, mip, labels, regions -> tuple(features_meta, mip, labels, regions) }

    ENDOMORPH_FEATURES(ch_endomorph_inputs)

    def merged_dir = (params.merged_output_dir ?: workflow.launchDir).toString()
    if (!new File(merged_dir).isAbsolute()) {
        throw new IllegalArgumentException("--merged_output_dir must be an absolute path: got '${merged_dir}'")
    }

    ENDOMORPH_MERGE(
        ENDOMORPH_FEATURES.out.csv.map { meta, cells, summary, gaps -> cells }.collect(),
        ENDOMORPH_FEATURES.out.csv.map { meta, cells, summary, gaps -> summary }.collect(),
        ENDOMORPH_FEATURES.out.csv.map { meta, cells, summary, gaps -> gaps }.collect(),
        merged_dir
    )
}
