include { CELLPOSE_SAM_SEGMENTATION as SEED  } from '../cellpose_sam_segmentation/main'
include { FEATURE_EXTRACTION                 } from '../../../modules/local/feature_extraction/main'
include { FILTER                             } from '../../../modules/local/filter/main'
include { CLEAN_CHANNEL                      } from '../../../modules/local/clean_channel/main'
include { CELLPOSE_SAM_SEGMENTATION as FINAL } from '../cellpose_sam_segmentation/main'

/*
 * Segments images in two passes with Cellpose-SAM: a seed segmentation, its objects measured and
 * filtered by size and shape, the segmented channel cleaned to the kept objects, and a final
 * segmentation of the cleaned image. Both passes are CELLPOSE_SAM_SEGMENTATION: an image that fits
 * one tile is one Cellpose job, a larger one is tiled and merged.
 *
 * ch_images: [meta, image], image a local OME-Zarr (e.g. a MIP). meta holds the CSV row's columns
 * (seed_*, cellpose_*, features_*, filter_*, clean_channel, resolution_level, x_min ... z_max,
 * use_physical_units, do_3D) and the output paths: seed_output, features_output, filter_output,
 * filter_csv_output, clean_output, labels_output. A blank label output (seed_output, labels_output) goes
 * to the work directory, the others to the task's directory.
 */
workflow CELLPOSE_SAM_TWO_PASS {

    take:
    ch_images
    val_label_offset_step
    val_multicut_beta

    main:

    ch_versions = Channel.empty()

    // [meta, path, ...] -> [meta.id, path, ...], to join the outputs of the steps by image.
    def byId = { ch -> ch.map { items -> [items[0].id] + items.subList(1, items.size()) } }
    // A label image written by tiles has one path every job writes to: absolute, on a filesystem
    // every job sees; a blank output column puts it in the work directory.
    def labelsPath = { m, String column, String name ->
        Utils.normalizeOptionalText(m[column]) ?: "${workflow.workDir}/cellpose_sam_two_pass/${m.id}_${name}.ome.zarr".toString()
    }
    def cropBounds = { m ->
        ['x_min', 'x_max', 'y_min', 'y_max', 'z_min', 'z_max'].collectEntries { k -> [(k): Utils.parseOptionalFloat(m[k], k)] }
    }

    def seedMeta = { m ->
        Utils.requireColumnValue(m, 'seed_channels')
        def settings = Utils.cellposeSettings(m, params, 'seed_')
        settings + [
            id                : m.id,
            labels_output     : labelsPath(m, 'seed_output', 'seed_labels'),
            halo              : settings.halo != null ? settings.halo : 20.0,
            use_physical_units: Utils.boolSetting(m, 'seed_use_physical_units', params) ?: false,
            resolution_level  : 0,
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
            id               : m.id,
            zarr_output      : m.filter_output,
            csv_output       : m.filter_csv_output,
            filter_min_area  : Utils.parseOptionalFloat(m.filter_min_area, 'filter_min_area'),
            filter_max_area  : Utils.parseOptionalFloat(m.filter_max_area, 'filter_max_area'),
            filter_properties: Utils.normalizeOptionalText(m.filter_properties),
        ]
    }

    // The channel to clean: clean_channel, else the first seed channel.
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
        def settings = Utils.cellposeSettings(m, params)
        def level = Utils.intSetting(m, 'resolution_level', params)
        settings + [
            id                : m.id,
            labels_output     : labelsPath(m, 'labels_output', 'labels'),
            resolution_level  : level != null ? level : 0,
            use_physical_units: Utils.boolSetting(m, 'use_physical_units', params) ?: false,
            do_3D             : Utils.boolSetting(m, 'do_3D', params) ?: false,
            halo              : settings.halo != null ? settings.halo : 20.0,
        ] + cropBounds(m)
    }

    // [id, meta, image]
    ch_by_id = ch_images.map { meta, image -> tuple(meta.id, meta, image) }

    SEED(ch_images.map { meta, image -> tuple(seedMeta(meta), image) }, val_label_offset_step, val_multicut_beta)
    ch_seed_labels = byId(SEED.out.labels)

    FEATURE_EXTRACTION(
        ch_by_id.join(ch_seed_labels).map { id, meta, image, labels -> tuple(featuresMeta(meta), image, labels) }
    )
    ch_versions = ch_versions.mix(FEATURE_EXTRACTION.out.versions)

    FILTER(
        ch_by_id.join(ch_seed_labels).join(byId(FEATURE_EXTRACTION.out.csv))
            .map { id, meta, image, labels, csv -> tuple(filterMeta(meta), labels, csv) }
    )
    ch_versions = ch_versions.mix(FILTER.out.versions)

    CLEAN_CHANNEL(
        ch_by_id.join(FILTER.out.zarr_csv.map { meta, labels, csv -> tuple(meta.id, labels) })
            .map { id, meta, image, labels -> tuple(cleanMeta(meta), image, labels) }
    )
    ch_versions = ch_versions.mix(CLEAN_CHANNEL.out.versions)

    FINAL(
        ch_by_id.join(byId(CLEAN_CHANNEL.out.zarr)).map { id, meta, image, clean -> tuple(finalMeta(meta), clean) },
        val_label_offset_step,
        val_multicut_beta
    )

    emit:
    seed_labels = SEED.out.labels               // [meta, seed labels]
    features    = FEATURE_EXTRACTION.out.csv    // [meta, features of the seed objects]
    filtered    = FILTER.out.zarr_csv           // [meta, kept seed labels, their CSV]
    clean       = CLEAN_CHANNEL.out.zarr        // [meta, cleaned image]
    labels      = FINAL.out.labels              // [meta, final labels]
    versions    = ch_versions.mix(SEED.out.versions, FINAL.out.versions)
}
