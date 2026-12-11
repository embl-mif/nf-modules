include { TILE_CONSTRUCTOR      } from '../../../modules/local/tileconstructor/main'
include { CELLPOSE_SAM_ZARR_MIF } from '../../../modules/local/cellpose_sam_zarr_mif/main'
include { LOCAL_LABEL_MATCHER   } from '../../../modules/local/local_label_matcher/main'
include { LABEL_SOLVER          } from '../../../modules/local/label_solver/main'
include { ZARRSMITH_FUSE_LABELS as ZARRSMITH_FUSE_LABELS_ALLOCATE } from '../../../modules/local/zarrsmith_fuse_labels/main'
include { ZARRSMITH_FUSE_LABELS as ZARRSMITH_FUSE_LABELS_WRITE    } from '../../../modules/local/zarrsmith_fuse_labels/main'
include { ZARRSMITH_PYRAMID                                       } from '../../../modules/local/zarrsmith_pyramid/main'

/*
 * Segments images tile by tile with Cellpose-SAM and merges the tiles into one label OME-Zarr per image.
 *
 * Images may be local paths or remote addresses (https://, s3://, gs://, given as Strings): ZarrSmith and
 * the Cellpose script read them in place (params.storage_options for an S3 endpoint or profile).
 *
 * Time-lapses: every tile is segmented in batches of timepoints (timepoints_per_job), one GPU job per
 * tile and batch, each writing one store with a t axis. Matching and solving run per timepoint (an
 * object at timepoint 0 is not the one with the same ids at timepoint 1). Images without t are one batch.
 *
 * Fusion, per image: ZarrSmith allocates the output once, then one job per batch of timepoints (and per
 * share of the regions, fuse_shares) writes level 0, then the pyramid is built once every job is done.
 * Each step waits only for the tiles (or batch) of its own image, not for the other images of the run.
 */
workflow TILED_CELLPOSE_SAM_ZARR {

    take:
    ch_images
    val_label_offset_step
    val_multicut_beta

    main:

    ch_versions = Channel.empty()

    def repoRootDir = moduleDir.parent.parent.parent  // subworkflows/local/<name> -> the repository
    def noNeighborZarr  = file("${repoRootDir}/assets/NO_FILE")
    def noImageSentinel = file("${repoRootDir}/assets/NO_FILE")
    def noMapping       = file("${repoRootDir}/assets/NO_FILE")
    def tileConstructorKeys = ['halo', 'resolution_level', 'tile_overlap', 'tile_size_x', 'tile_size_y', 'tile_size_z',
                               'use_physical_units', 'x_min', 'x_max', 'y_min', 'y_max', 'z_min', 'z_max']
    // min_size and stitch_threshold reach the tiles for a workflow's ext.args (the module has no
    // input for them).
    def cellposeKeys = ['diameter', 'niter', 'segmentation_channels', 'flow_threshold', 'cellprob_threshold', 'halo',
                        'flow3D_smooth', 'min_size', 'stitch_threshold']

    // A per-image setting (CSV column, in meta), else the run's parameter, else the default.
    def setting = { meta, key, fallback ->
        def text = Utils.normalizeOptionalText(meta[key]) ?: Utils.normalizeOptionalText(params.get(key))
        def value = text != null ? Integer.parseInt(text) : fallback
        if (value < 1) { error "${key} must be at least 1 (image ${meta.id}), got ${value}." }
        value
    }
    // [t_min, t_max) of each batch of timepoints, or [null] for an image without a t axis or with one
    // timepoint (segmented, matched and fused as before, in one batch)
    def timepointBatches = { int sizeT, meta ->
        if (sizeT <= 1) { return [null] }
        def perJob = setting(meta, 'timepoints_per_job', 5)
        (0..<sizeT).step(perJob).collect { start -> [start, Math.min(start + perJob, sizeT)] }
    }
    def timepointOf = { String name ->
        def m = (name =~ /_t(\d+)_local_graph\.json$/)
        if (!m.find()) { error "No timepoint in the local graph name ${name}." }
        Integer.parseInt(m.group(1))
    }
    def defaultLabelsOutput = { srcId ->
        "${file(params.get('outdir') ?: 'results')}/masks/${srcId}_merged_labels.ome.zarr"
    }

    ch_split_images = ch_images.map { meta, image ->
        def (localImage, imageUri) = Utils.splitImageInput(image, noImageSentinel)
        tuple(meta.id.toString(), meta, image, localImage, imageUri)
    }

    // Tile budget: the most voxels one Cellpose tile may read, halo included. Axes without a
    // tile_size_<ax> are cut by ZarrSmith's planner to fit it. The default fits the first
    // attempt of the 'gpu' label in conf/embl_hd.config (about 2.7 GB + 329 bytes per input
    // voxel, measured at diameter 15, so per input voxel: tile_resize stays 1 by default).
    // Set it per image (CSV column max_tile_voxels) or for the run (--max_tile_voxels).
    // tile_resize (e.g. 30 / diameter) multiplies the voxels counted against the budget.
    // A time-lapse tile is read, segmented and written one timepoint at a time, so the budget does not
    // depend on timepoints_per_job (which sets the run time of a Cellpose job).
    def defaultMaxTileVoxels = 300_000_000L
    def tileConstructorMeta = { meta ->
        def budget = Utils.normalizeOptionalText(meta.max_tile_voxels) ?: Utils.normalizeOptionalText(params.get('max_tile_voxels'))
        def resize = Utils.normalizeOptionalText(meta.tile_resize)
        meta.subMap(tileConstructorKeys) + [
            id             : meta.id,
            max_tile_voxels: budget ? new BigDecimal(budget).toBigInteger() : defaultMaxTileVoxels,
            tile_resize    : resize ? resize as double : null,
        ]
    }

    TILE_CONSTRUCTOR( ch_split_images.map { id, meta, image, localImage, imageUri -> tuple(tileConstructorMeta(meta), localImage, imageUri) } )

    // One Cellpose job per tile and batch of timepoints.
    ch_image_tiles = TILE_CONSTRUCTOR.out.tiles
        .map { parentMeta, tileCsv -> tuple(parentMeta.id.toString(), tileCsv) }
        .join( TILE_CONSTRUCTOR.out.size_t.map { parentMeta, sizeT -> tuple(parentMeta.id.toString(), Integer.parseInt(sizeT.toString().trim())) } )
        .join( ch_split_images.map { id, meta, image, localImage, imageUri -> tuple(id, meta, image, localImage, imageUri) } )
        .flatMap { _srcId, tileCsv, sizeT, parentMeta, image, localImage, imageUri ->
            def rows = tileCsv.splitCsv(header: true)
            def batches = timepointBatches(sizeT, parentMeta)
            rows.collectMany { row -> batches.collect { batch ->
                def tileId = batch ? "${row.dataset_id}_t${batch[0]}" : row.dataset_id
                def tileMeta = parentMeta.subMap(cellposeKeys) + [
                    id: tileId,
                    tile_dataset_id: row.dataset_id,
                    source_dataset_id: row.source_dataset_id,
                    tile_id: row.tile_id,
                    tile_index: row.tile_index,
                    resolution_level: row.resolution_level,
                    x_min: row.x_min,
                    x_max: row.x_max,
                    y_min: row.y_min,
                    y_max: row.y_max,
                    z_min: row.z_min,
                    z_max: row.z_max,
                    tile_overlap_x: row.tile_overlap_x,
                    tile_overlap_y: row.tile_overlap_y,
                    tile_overlap_z: row.tile_overlap_z,
                    tile_size_x: row.tile_size_x,
                    tile_size_y: row.tile_size_y,
                    tile_size_z: row.tile_size_z,
                    // forward neighbours from the tile plan (blank at the end of an axis)
                    right_dataset_id : row.right_dataset_id,
                    right_tile_index : row.right_tile_index,
                    bottom_dataset_id: row.bottom_dataset_id,
                    bottom_tile_index: row.bottom_tile_index,
                    behind_dataset_id: row.behind_dataset_id,
                    behind_tile_index: row.behind_tile_index,
                    // the batch of timepoints [t_min, t_max) (null without a t axis), and how many jobs
                    // make up one batch (n_tiles) and one image (n_tiles * n_batches)
                    t_min: batch ? batch[0] : null,
                    t_max: batch ? batch[1] : null,
                    timepoints: batch ? (batch[0]..<batch[1]).join(' ') : null,
                    n_tiles: rows.size(),
                    n_batches: batches.size(),
                    use_physical_units: false,
                    do_3D: parentMeta.do_3D ?: false,
                    zarr_output: "${tileId}_labels.ome.zarr",
                    is_tiled: true,
                ]

                tuple(tileMeta, image, localImage, imageUri)
            } }
        }

    ch_cellpose_model = params.cellpose_model_path
        ? Channel.value(file(params.cellpose_model_path, checkIfExists: true))
        : Channel.value(file("${repoRootDir}/assets/NO_MODEL_FILE"))

    CELLPOSE_SAM_ZARR_MIF(
        ch_image_tiles.map { meta, image, localImage, imageUri -> tuple(meta, localImage, imageUri) },
        ch_cellpose_model
    )

    ch_all_labels = CELLPOSE_SAM_ZARR_MIF.out.labels

    // Matching, per image and batch once its tiles are segmented: every tile's meta already names its
    // forward neighbours (TILE_CONSTRUCTOR, from the tile plan); here they are resolved to the
    // neighbours' stores of the same batch.
    ch_local_matcher_input = ch_all_labels
        .map { meta, label -> tuple(groupKey("${meta.source_dataset_id}@${meta.t_min}".toString(), meta.n_tiles as int), meta, label) }
        .groupTuple()
        .flatMap { _key, metas, labels ->
            def tiles = [metas, labels].transpose()
            def labelByTile = tiles.collectEntries { meta, label -> [(meta.tile_dataset_id): label] }
            tiles.collect { meta, selfLabel ->
                tuple(meta + [label_offset_step: val_label_offset_step], selfLabel,
                      labelByTile[meta.right_dataset_id]  ?: noNeighborZarr,
                      labelByTile[meta.bottom_dataset_id] ?: noNeighborZarr,
                      labelByTile[meta.behind_dataset_id] ?: noNeighborZarr)
            }
        }

    LOCAL_LABEL_MATCHER(ch_local_matcher_input)

    // One graph per tile and timepoint; solved per image and timepoint once every tile's graph is in.
    ch_local_graphs_grouped = LOCAL_LABEL_MATCHER.out.local_graph
        .flatMap { meta, jsons -> (jsons instanceof List ? jsons : [jsons]).collect { json -> tuple(meta, json) } }
        .map { meta, json ->
            def timepoint = meta.t_min != null ? timepointOf(json.name) : null
            tuple(groupKey("${meta.source_dataset_id}@${timepoint}".toString(), meta.n_tiles as int), meta + [timepoint: timepoint], json)
        }
        .groupTuple()
        .map { _key, metas, jsons ->
            def meta = metas[0]
            def solverMeta = [
                id: meta.timepoint != null ? "${meta.source_dataset_id}_t${meta.timepoint}" : meta.source_dataset_id,
                source_dataset_id: meta.source_dataset_id,
                timepoint: meta.timepoint,
                t_min: meta.t_min,
                t_max: meta.t_max,
                beta: val_multicut_beta,
            ]
            tuple(solverMeta, jsons)
        }

    LABEL_SOLVER(ch_local_graphs_grouped)

    // Fusion of one image: every tile store (placed by its own NGFF translation, its first timepoint
    // t_min), the tile indices that set each tile's label offset, and the solver's mappings.
    ch_fuse_base = ch_all_labels
        .map { meta, label -> tuple(groupKey(meta.source_dataset_id.toString(), (meta.n_tiles as int) * (meta.n_batches as int)), meta, label) }
        .groupTuple()
        .map { _key, metas, labels -> tuple(metas[0].source_dataset_id.toString(), metas, labels) }
        .join( ch_split_images.map { id, meta, image, localImage, imageUri -> tuple(id, meta, localImage, imageUri) } )
        .map { srcId, metas, labels, parentMeta, localImage, imageUri ->
            def timelapse = metas[0].t_min != null
            def mergedMeta = [
                id               : srcId,
                dtype            : 'uint32',
                data_type        : 'label',
                // one path every job writes to: absolute, on a filesystem every job sees
                zarr_output      : Utils.resolveOutput(parentMeta, 'labels_output', defaultLabelsOutput(srcId), srcId),
                label_offset_step: val_label_offset_step,
                resolution_level : parentMeta.resolution_level,
                timelapse        : timelapse,
                n_batches        : metas[0].n_batches as int,
                fuse_shares      : setting(parentMeta, 'fuse_shares', 1),
            ]
            def rows = [metas, labels].transpose().collect { meta, label -> [meta.tile_index, label.name, meta.t_min] }
            tuple(srcId, mergedMeta, labels, rows, localImage, imageUri)
        }

    ZARRSMITH_FUSE_LABELS_ALLOCATE(
        ch_fuse_base.map { srcId, meta, labels, rows, localImage, imageUri ->
            tuple(meta + [fuse_step: 'allocate'], labels, rows, noMapping, localImage, imageUri)
        }
    )
    ch_versions = ch_versions.mix(ZARRSMITH_FUSE_LABELS_ALLOCATE.out.versions)

    // The mappings of one batch of timepoints (one mapping without a t axis).
    ch_batch_mappings = LABEL_SOLVER.out.global_mapping
        .map { meta, json ->
            def size = meta.timepoint != null ? (meta.t_max as int) - (meta.t_min as int) : 1
            tuple(groupKey("${meta.source_dataset_id}@${meta.t_min}".toString(), size), meta, json)
        }
        .groupTuple()
        .map { _key, metas, jsons -> tuple(metas[0].source_dataset_id.toString(), metas[0].t_min, metas[0].t_max, jsons) }

    // One write job per batch of timepoints and share of the regions, once the output is allocated.
    ch_write = ch_fuse_base
        .join( ZARRSMITH_FUSE_LABELS_ALLOCATE.out.zarr.map { meta, _zarr -> tuple(meta.id.toString(), true) } )
        .combine( ch_batch_mappings, by: 0 )
        .flatMap { srcId, meta, labels, rows, localImage, imageUri, _allocated, tMin, tMax, jsons ->
            def shares = meta.fuse_shares as int
            (1..shares).collect { k ->
                def writeMeta = meta + [
                    fuse_step    : 'write',
                    timepoints   : tMin != null ? ((tMin as int)..<(tMax as int)).toList() : null,
                    write_regions: shares > 1 ? "${k}/${shares}" : null,
                ]
                tuple(writeMeta, labels, rows, jsons, localImage, imageUri)
            }
        }

    ZARRSMITH_FUSE_LABELS_WRITE(ch_write)
    ch_versions = ch_versions.mix(ZARRSMITH_FUSE_LABELS_WRITE.out.versions)

    // The pyramid, once every batch and share of the image is written: ZARRSMITH_PYRAMID on the label
    // image itself (meta.zarr_output, absolute), so ZarrSmith also checks the write jobs' records and
    // refuses while one is missing. An empty method: the one recorded at allocation (nearest for labels).
    ch_pyramid = ZARRSMITH_FUSE_LABELS_WRITE.out.zarr
        .map { meta, zarr -> tuple(groupKey(meta.id.toString(), (meta.n_batches as int) * (meta.fuse_shares as int)), meta, zarr) }
        .groupTuple()
        .map { _key, metas, zarrs ->
            tuple(metas[0].findAll { k, v -> !(k in ['fuse_step', 'timepoints', 'write_regions']) }, zarrs[0], '')
        }

    ZARRSMITH_PYRAMID(ch_pyramid)
    ch_versions = ch_versions.mix(ZARRSMITH_PYRAMID.out.versions)

    emit:
    labels   = ZARRSMITH_PYRAMID.out.zarr
    versions = ch_versions
}
