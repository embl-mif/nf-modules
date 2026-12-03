#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { ZARRSMITH_CONVERSION                    } from '../../modules/local/zarrsmith_conversion/main'
include { ZARRSMITH_MIP                           } from '../../modules/local/zarrsmith_mip/main'
include { ZARRSMITH_FEATURE_EXTRACTION            } from '../../modules/local/zarrsmith_feature_extraction/main'
include { ZARRSMITH_FILTER                        } from '../../modules/local/zarrsmith_filter/main'
include { ZARRSMITH_CLEAN_CHANNEL                 } from '../../modules/local/zarrsmith_clean_channel/main'
include { CELLPOSE_SAM_ZARR_MIF as CELLPOSE_SEED  } from '../../modules/local/cellpose_sam_zarr_mif/main'
include { CELLPOSE_SAM_ZARR_MIF as CELLPOSE_FINAL } from '../../modules/local/cellpose_sam_zarr_mif/main'
include { ZARRSMITH_ENDOMORPH_REGIONS             } from '../../modules/local/zarrsmith_endomorph_regions/main'
include { ZARRSMITH_ENDOMORPH_FEATURES            } from '../../modules/local/zarrsmith_endomorph_features/main'
include { ZARRSMITH_ENDOMORPH_MERGE               } from '../../modules/local/zarrsmith_endomorph_merge/main'

workflow {
    def repoRootDir = workflow.projectDir.getParent().getParent()

    def resolveIntermediate = { row, String column, String datasetId ->
        Utils.normalizeOptionalText(row[column])
            ? Utils.resolveOutput(row, column, null, datasetId)
            : null
    }

    ch_cellpose_model = Channel.value(
        params.cellpose_model_path
            ? file(params.cellpose_model_path, checkIfExists: true)
            : file("${repoRootDir}/assets/NO_MODEL_FILE")
    )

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

            Utils.requireColumnValue(row, 'seed_channels')
            def seed_halo = Utils.parseOptionalFloat(row.seed_halo, 'seed_halo')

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

                seed_segmentation_channels: Utils.normalizeOptionalText(row.seed_channels),
                seed_halo                 : seed_halo != null ? seed_halo : 20.0,
                seed_diameter             : Utils.parseOptionalInt(row.seed_diameter, 'seed_diameter'),
                seed_niter                : Utils.parseOptionalInt(row.seed_niter, 'seed_niter'),
                seed_flow_threshold       : Utils.parseOptionalFloat(row.seed_flow_threshold, 'seed_flow_threshold'),
                seed_cellprob_threshold   : Utils.parseOptionalFloat(row.seed_cellprob_threshold, 'seed_cellprob_threshold'),
                seed_use_physical_units   : Utils.normalizeOptionalText(row.seed_use_physical_units)?.toBoolean() ?: false,
                seed_do_3D                : Utils.normalizeOptionalText(row.seed_do_3D)?.toBoolean() ?: false,
            ]

            tuple(meta + [remote_input: remote_input != null], input_dataset)
        }
        .branch { meta, _input ->
            remote: meta.remote_input
            local: true
        }

    ZARRSMITH_CONVERSION(zarrsmith_inputs_ch.local)

    // the converted images, and the remote ones as they are (addresses, read in place)
    ch_images = ZARRSMITH_CONVERSION.out.zarr.mix(zarrsmith_inputs_ch.remote)

    def boolOrFalse = { value ->
        def text = Utils.normalizeOptionalText(value)
        text ? text.toBoolean() : false
    }

    def cropBounds = { m ->
        [
            x_min: Utils.parseOptionalFloat(m.x_min, 'x_min'),
            x_max: Utils.parseOptionalFloat(m.x_max, 'x_max'),
            y_min: Utils.parseOptionalFloat(m.y_min, 'y_min'),
            y_max: Utils.parseOptionalFloat(m.y_max, 'y_max'),
            z_min: Utils.parseOptionalFloat(m.z_min, 'z_min'),
            z_max: Utils.parseOptionalFloat(m.z_max, 'z_max'),
        ]
    }

    def seedMeta = { m ->
        [
            id                   : m.id,
            zarr_output          : m.seed_output,
            segmentation_channels: m.seed_segmentation_channels,
            halo                 : m.seed_halo,
            diameter             : m.seed_diameter,
            niter                : m.seed_niter,
            flow_threshold       : m.seed_flow_threshold,
            cellprob_threshold   : m.seed_cellprob_threshold,
            use_physical_units   : m.seed_use_physical_units,
            do_3D                : m.seed_do_3D,
            resolution_level     : 0,
        ] + cropBounds(m)
    }

    def featuresMeta = { m ->
        def level = Utils.parseOptionalInt(m.features_resolution_level, 'features_resolution_level')
        [
            id                                  : m.id,
            csv_output                          : m.features_output,
            features_intensity_resolution_level : level != null ? level : 0,
            features_labels_resolution_level    : level != null ? level : 0,
            features_channels                   : Utils.normalizeOptionalText(m.features_channels),
            features_extra_properties           : Utils.normalizeOptionalText(m.features_extra_properties),
            features_extra_intensity_properties : Utils.normalizeOptionalText(m.features_extra_intensity_properties),
            features_intensity_percentiles      : Utils.normalizeOptionalText(m.features_intensity_percentiles),
        ]
    }

    def filterMeta = { m ->
        [
            id              : m.id,
            zarr_output     : m.filter_output,
            csv_output      : m.filter_csv_output,
            filter_min_area : Utils.parseOptionalFloat(m.filter_min_area, 'filter_min_area'),
            filter_max_area : Utils.parseOptionalFloat(m.filter_max_area, 'filter_max_area'),
            filter_properties: Utils.normalizeOptionalText(m.filter_properties),
        ]
    }

    def cleanMeta = { m ->
        def clean_channel = Utils.parseOptionalInt(m.clean_channel, 'clean_channel')
        def default_clean_channel = (Utils.normalizeOptionalText(m.seed_channels).split(/[;,\s]+/).findAll { it })[0] as int
        [
            id           : m.id,
            zarr_output  : m.clean_output,
            clean_channel: clean_channel != null ? clean_channel : default_clean_channel,
        ]
    }

    def finalMeta = { m ->
        def level = Utils.parseOptionalInt(m.resolution_level, 'resolution_level')
        def halo  = Utils.parseOptionalFloat(m.cellpose_halo, 'cellpose_halo')
        [
            id                   : m.id,
            zarr_output          : m.labels_output,
            resolution_level     : level != null ? level : (params.resolution_level != null ? params.resolution_level as int : 0),
            use_physical_units   : boolOrFalse(m.use_physical_units),
            do_3D                : boolOrFalse(m.do_3D),
            diameter             : Utils.parseOptionalInt(m.cellpose_diameter, 'cellpose_diameter'),
            niter                : Utils.parseOptionalInt(m.cellpose_niter, 'cellpose_niter'),
            segmentation_channels: Utils.normalizeOptionalText(m.cellpose_channels),
            flow_threshold       : Utils.parseOptionalFloat(m.cellpose_flow_threshold, 'cellpose_flow_threshold'),
            cellprob_threshold   : Utils.parseOptionalFloat(m.cellpose_cellprob_threshold, 'cellpose_cellprob_threshold'),
            halo                 : halo != null ? halo : (params.cellpose_halo != null ? params.cellpose_halo as float : 20.0),
        ] + cropBounds(m)
    }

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

    ZARRSMITH_MIP(
        ch_images.map { meta, zarr_path ->
            def (local_image, image_uri) = Utils.splitImageInput(zarr_path, file("${repoRootDir}/assets/NO_FILE"))
            tuple(meta + [zarr_output: meta.mip_output, input_uri: image_uri], local_image)
        }
    )

    ch_mip = ZARRSMITH_MIP.out.zarr

    ch_seed_inputs = ch_mip
        .map { meta, zarr_path ->
            def (local_image, image_uri) = Utils.splitImageInput(zarr_path, noImageSentinel)
            tuple(seedMeta(meta), local_image, image_uri)
        }

    CELLPOSE_SEED(ch_seed_inputs, ch_cellpose_model)

    ch_seed_labels = CELLPOSE_SEED.out.labels.map { meta, labels -> tuple(meta.id, labels) }

    ch_features_inputs = ch_mip
        .map { meta, zarr -> tuple(meta.id, featuresMeta(meta), zarr) }
        .join(ch_seed_labels)
        .map { id, features_meta, intensity, labels -> tuple(features_meta, intensity, labels) }

    ZARRSMITH_FEATURE_EXTRACTION(ch_features_inputs)

    ch_filter_inputs = ch_mip
        .map { meta, zarr -> tuple(meta.id, filterMeta(meta)) }
        .join(ch_seed_labels)
        .join(ZARRSMITH_FEATURE_EXTRACTION.out.csv.map { meta, csv -> tuple(meta.id, csv) })
        .map { id, filter_meta, labels, csv -> tuple(filter_meta, labels, csv) }

    ZARRSMITH_FILTER(ch_filter_inputs)

    ch_clean_inputs = ch_mip
        .map { meta, intensity -> tuple(meta.id, cleanMeta(meta), intensity) }
        .join(ZARRSMITH_FILTER.out.zarr_csv.map { meta, labels, csv -> tuple(meta.id, labels) })
        .map { id, clean_meta, intensity, labels -> tuple(clean_meta, intensity, labels) }

    ZARRSMITH_CLEAN_CHANNEL(ch_clean_inputs)

    ch_final_inputs = ch_mip
        .map { meta, zarr -> tuple(meta.id, meta) }
        .join(ZARRSMITH_CLEAN_CHANNEL.out.zarr.map { meta, zarr_path -> tuple(meta.id, zarr_path) })
        .map { id, meta, zarr_path ->
            def (local_image, image_uri) = Utils.splitImageInput(zarr_path, noImageSentinel)
            tuple(finalMeta(meta), local_image, image_uri)
        }

    CELLPOSE_FINAL(ch_final_inputs, ch_cellpose_model)

    ch_final_labels = CELLPOSE_FINAL.out.labels.map { meta, labels -> tuple(meta.id, labels) }

    ch_regions_inputs = ch_mip
        .map { meta, mip -> tuple(meta.id, regionsMeta(meta), mip) }
        .join(ch_final_labels)
        .join(ZARRSMITH_CLEAN_CHANNEL.out.zarr.map { meta, clean -> tuple(meta.id, clean) })
        .map { id, regions_meta, mip, labels, clean -> tuple(regions_meta, labels, mip, clean) }

    ZARRSMITH_ENDOMORPH_REGIONS(ch_regions_inputs)

    ch_endomorph_inputs = ch_mip
        .map { meta, mip -> tuple(meta.id, endomorphFeaturesMeta(meta), mip) }
        .join(ch_final_labels)
        .join(ZARRSMITH_ENDOMORPH_REGIONS.out.zarr.map { meta, regions -> tuple(meta.id, regions) })
        .map { id, features_meta, mip, labels, regions -> tuple(features_meta, mip, labels, regions) }

    ZARRSMITH_ENDOMORPH_FEATURES(ch_endomorph_inputs)

    def merged_dir = (params.merged_output_dir ?: workflow.launchDir).toString()
    if (!new File(merged_dir).isAbsolute()) {
        throw new IllegalArgumentException("--merged_output_dir must be an absolute path: got '${merged_dir}'")
    }

    ZARRSMITH_ENDOMORPH_MERGE(
        ZARRSMITH_ENDOMORPH_FEATURES.out.csv.map { meta, cells, summary, gaps -> cells }.collect(),
        ZARRSMITH_ENDOMORPH_FEATURES.out.csv.map { meta, cells, summary, gaps -> summary }.collect(),
        ZARRSMITH_ENDOMORPH_FEATURES.out.csv.map { meta, cells, summary, gaps -> gaps }.collect(),
        merged_dir
    )
}
