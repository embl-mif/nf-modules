include { EXTRACT_ILASTIK_CLASSES } from '../../../modules/local/extract_ilastik_classes/main'
include { ZARRSMITH_ALLOCATE      } from '../../../modules/local/zarrsmith_allocate/main'
include { ILASTIK_ZARR            } from '../../../modules/local/ilastik_zarr/main'
include { ZARRSMITH_PYRAMID       } from '../../../modules/local/zarrsmith_pyramid/main'

workflow ILASTIK_ZARR_PIPELINE {

    take:
    ilastik_input_ch
    ch_project

    main:
    ch_versions = Channel.empty()

    def repoRootDir = moduleDir.parent.parent.parent  // subworkflows/local/<name> -> the repository
    def noImageSentinel = file("${repoRootDir}/assets/NO_FILE")

    EXTRACT_ILASTIK_CLASSES(ch_project)
    ch_versions = ch_versions.mix(EXTRACT_ILASTIK_CLASSES.out.versions)

    ch_channel_info = EXTRACT_ILASTIK_CLASSES.out.classes
        .map { json -> new groovy.json.JsonSlurper().parseText(json.text) }

    ch_split_ilastik_input = ilastik_input_ch
        .map { meta, raw_zarr, zarr_output ->
            def (localRawZarr, rawZarrUri) = Utils.splitImageInput(raw_zarr, noImageSentinel)
            tuple(meta, localRawZarr, rawZarrUri, zarr_output)
        }

    // The probability store: the raw image's geometry, pyramid levels and zarr format, float32, one
    // channel per class of the project; with a tile plan (ilastik_tile), write blocks of one tile
    // stride (meta.write_block), so the tiles' cores can be written in parallel
    ch_prealloc_input = ch_split_ilastik_input
        .combine(ch_channel_info)
        .map { meta, localRawZarr, rawZarrUri, zarr_output, channelInfo ->
            def prealloc_meta = meta.clone()
            prealloc_meta.num_channels   = channelInfo.num_channels
            prealloc_meta.channel_labels = channelInfo.channel_labels
            prealloc_meta.dtype          = "float32"
            prealloc_meta.t_min = null
            prealloc_meta.t_max = null
            prealloc_meta.z_min = null
            prealloc_meta.z_max = null
            prealloc_meta.y_min = null
            prealloc_meta.y_max = null
            prealloc_meta.x_min = null
            prealloc_meta.x_max = null
            prealloc_meta.zarr_output = zarr_output
            tuple(prealloc_meta, localRawZarr, rawZarrUri, zarr_output)
        }

    ch_prealloc_unique = ch_prealloc_input
        .map { meta, localRawZarr, rawZarrUri, zarr_output -> tuple(zarr_output, meta, localRawZarr, rawZarrUri) }
        .unique { it[0] }
        .map { zarr_output, meta, localRawZarr, rawZarrUri -> tuple(meta, localRawZarr, rawZarrUri) }

    ZARRSMITH_ALLOCATE(ch_prealloc_unique)
    ch_versions = ch_versions.mix(ZARRSMITH_ALLOCATE.out.versions)

    ch_ilastik_ready = ch_split_ilastik_input
        .map { meta, localRawZarr, rawZarrUri, zarr_output -> tuple(zarr_output, meta, localRawZarr, rawZarrUri) }
        .combine(
            ZARRSMITH_ALLOCATE.out.zarr.map { m, zarr -> tuple(m.zarr_output, zarr) },
            by: 0
        )
        .map { zarr_output, meta, localRawZarr, rawZarrUri, prealloc_zarr ->
            tuple(meta, localRawZarr, rawZarrUri, prealloc_zarr)
        }

    ILASTIK_ZARR(ch_ilastik_ready, ch_project)
    ch_versions = ch_versions.mix(ILASTIK_ZARR.out.versions)

    // One pyramid per image, once every tile of that image is written (meta.n_tiles, 1 when the image
    // is not tiled): an image does not wait for the tiles of the other images of the run.
    ch_ready_for_pyramid = ILASTIK_ZARR.out.zarr
        .map { meta, zarr_output -> tuple(groupKey(meta.id.toString(), (meta.n_tiles ?: 1) as int), meta, zarr_output) }
        .groupTuple()
        .map { _key, metas, zarrs -> tuple(metas[0], zarrs[0], "mean") }

    // ilastik wrote level 0: the other levels averaged from it, as the raw image's
    ZARRSMITH_PYRAMID(ch_ready_for_pyramid)
    ch_versions = ch_versions.mix(ZARRSMITH_PYRAMID.out.versions)

    emit:
    probabilities = ZARRSMITH_PYRAMID.out.zarr
    versions      = ch_versions
}
