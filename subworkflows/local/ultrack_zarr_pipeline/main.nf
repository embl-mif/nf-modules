include { ZARRSMITH_ALLOCATE } from '../../../modules/local/zarrsmith_allocate/main'
include { RUN_ULTRACK        } from '../../../modules/local/run_ultrack/main'
include { ZARRSMITH_PYRAMID  } from '../../../modules/local/zarrsmith_pyramid/main'

workflow ULTRACK_ZARR_PIPELINE {

    take:
    ch_ultrack_input
    val_config_toml

    main:
    ch_versions = Channel.empty()
    def repoRootDir = moduleDir.parent.parent.parent  // subworkflows/local/<name> -> the repository

    def noRawImageSentinel = file("${repoRootDir}/assets/NO_RAW_IMAGE")
    def noProbZarrSentinel = file("${repoRootDir}/assets/NO_PROB_ZARR")
    def noLabelsZarr       = file("${repoRootDir}/assets/NO_LABELS_ZARR")
    def noContoursZarr     = file("${repoRootDir}/assets/NO_CONTOURS_ZARR")

    def intOr = { meta, column, fallback ->
        def value = Utils.parseOptionalInt(meta[column], column)
        value != null ? value : fallback
    }
    def floatOr = { meta, column, fallback ->
        def value = Utils.parseOptionalFloat(meta[column], column)
        value != null ? value : fallback
    }

    // The tracked-labels store: the raw image's geometry, pyramid levels and zarr format (the Ultrack
    // container writes level 0 with zarr 2), int32 labels with a channel axis of 1 (run_ultrack.py
    // writes tczyx), cropped to the tracked timepoints
    def preallocMeta = { meta ->
        [
            id           : meta.id,
            num_channels : 1,
            dtype        : 'int32',
            data_type    : 'label',
            zarr_output  : meta.zarr_output,
            t_min        : intOr(meta, 't_min', 0),
            t_max        : intOr(meta, 't_max', 5),
        ]
    }

    def ultrackMeta = { meta ->
        [
            id                 : meta.id,
            zarr_output        : meta.zarr_output,
            foreground_channel : intOr(meta, 'foreground_channel', 1),
            contours_channel   : intOr(meta, 'contours_channel', null),
            raw_channel        : intOr(meta, 'raw_channel', 0),
            t_min              : intOr(meta, 't_min', 0),
            t_max              : intOr(meta, 't_max', 5),
            min_area           : intOr(meta, 'min_area', 200),
            max_area           : intOr(meta, 'max_area', 20000),
            max_distance       : floatOr(meta, 'max_distance', 10.0),
            distance_weight    : floatOr(meta, 'distance_weight', null),
            solution_gap       : floatOr(meta, 'solution_gap', 0.1),
            time_limit         : intOr(meta, 'time_limit', 600),
            scale_z            : floatOr(meta, 'scale_z', null),
            scale_y            : floatOr(meta, 'scale_y', null),
            scale_x            : floatOr(meta, 'scale_x', null),
        ]
    }

    ch_split_ultrack_input = ch_ultrack_input
        .map { meta, prob_zarr, raw_image ->
            def (localRawImage, rawImageUri) = Utils.splitImageInput(raw_image, noRawImageSentinel)
            def (localProbZarr, probZarrUri) = Utils.splitImageInput(prob_zarr, noProbZarrSentinel)
            tuple(meta.id, meta, localRawImage, rawImageUri, localProbZarr, probZarrUri)
        }

    ch_prealloc_input = ch_split_ultrack_input
        .map { id, meta, localRawImage, rawImageUri, localProbZarr, probZarrUri ->
            tuple(preallocMeta(meta), localRawImage, rawImageUri)
        }

    ZARRSMITH_ALLOCATE(ch_prealloc_input)
    ch_versions = ch_versions.mix(ZARRSMITH_ALLOCATE.out.versions)

    ch_ultrack = ch_split_ultrack_input
        .combine(
            ZARRSMITH_ALLOCATE.out.zarr.map { meta, zarr -> tuple(meta.id, zarr) },
            by: 0
        )
        .map { id, meta, localRawImage, rawImageUri, localProbZarr, probZarrUri, prealloc_zarr ->
            tuple(
                ultrackMeta(meta),
                noLabelsZarr, null,
                localProbZarr, probZarrUri,
                noContoursZarr, null,
                localRawImage, rawImageUri,
                prealloc_zarr
            )
        }

    RUN_ULTRACK(ch_ultrack, val_config_toml)
    ch_versions = ch_versions.mix(RUN_ULTRACK.out.versions)

    ch_ready_for_pyramid = RUN_ULTRACK.out.tracked_zarr
        .map { meta, output_zarr -> tuple(meta, output_zarr, "nearest") }

    // Ultrack wrote level 0: the other levels sampled from it (labels are never averaged)
    ZARRSMITH_PYRAMID(ch_ready_for_pyramid)
    ch_versions = ch_versions.mix(ZARRSMITH_PYRAMID.out.versions)

    emit:
    tracked_zarr = ZARRSMITH_PYRAMID.out.zarr
    versions     = ch_versions
}
