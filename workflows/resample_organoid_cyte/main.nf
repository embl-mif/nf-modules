#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// organoid_cyte with a resampling step: microscopy dataset -> OME-Zarr -> new pixel size, tiled
// Cellpose-SAM segmentation merged into one label OME-Zarr, then per-cell features against the
// (resampled) image. See README.md.

include { ZARRSMITH_CONVERSION            } from '../../modules/local/zarrsmith_conversion/main'
include { ZARRSMITH_RESAMPLE              } from '../../modules/local/zarrsmith_resample/main'
include { TILED_CELLPOSE_SAM_ZARR         } from '../../subworkflows/local/tiled_cellpose_sam_zarr/main'
include { ORGANOIDCYTE_FEATURE_EXTRACTION } from '../../modules/local/organoidcyte_feature_extraction/main'

workflow {
    def outdir = file(params.outdir).toString()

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
    // An output column: an absolute path, or blank for the default path given here.
    def outputPath = { Map row, String column, String defaultPath ->
        Utils.resolveOutput(row, column, defaultPath, row.id)
    }
    // [meta, path, ...] -> [meta.id, path, ...], to join the outputs of the steps by sample.
    def byId = { ch -> ch.map { items -> [items[0].id] + items.subList(1, items.size()) } }
    def noImageSentinel = file("${workflow.projectDir.getParent().getParent()}/assets/NO_FILE")

    // ---------------------------------------------------------------------------------------
    // Input CSV: one row per dataset
    // ---------------------------------------------------------------------------------------
    def rowIndex = new java.util.concurrent.atomic.AtomicInteger(0)
    ch_input = Channel
        .fromPath(params.input_csv, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            def index = rowIndex.getAndIncrement()
            // A remote OME-Zarr (https://, s3://, gs://) is not converted: it is resampled, or segmented
            // and measured, in place.
            def remote = Utils.remoteInput(Utils.requireColumnValue(row, 'input'))
            def input  = remote ?: file(row.input, checkIfExists: true)
            def name   = remote ? Utils.remoteName(remote) : input.simpleName
            def id     = text(row.dataset_id) ?: "${name}_${index + 1}".toString()
            tuple(id, row + [id: id, remote_input: remote != null], input)
        }
    ch_rows = ch_input.map { id, row, input -> tuple(id, row) }
    ch_split = ch_input.branch { id, row, input ->
        remote: row.remote_input
        local: true
    }

    // ---------------------------------------------------------------------------------------
    // 1. Conversion to OME-Zarr
    // ---------------------------------------------------------------------------------------
    def conversionColumns = ['microscope', 'scene_index', 'channel_names', 'channel_colors', 'chunk_size',
                             'max_size(MB)', 'zarr_format', 'num_levels', 'downscale_factor', 'subset',
                             'shards', 'shard_target_mb', 'shard_exclude_axes', 'num_workers', 'drop_singleton']
    def conversionMeta = { Map row ->
        [id: row.id, zarr_output: outputPath(row, 'output', "${row.id}.ome.zarr")] +
            conversionColumns.collectEntries { key -> [(key): setting(row, key)] }.findAll { key, value -> value != null }
    }

    ZARRSMITH_CONVERSION(ch_split.local.map { id, row, input -> tuple(conversionMeta(row), input) })

    // ---------------------------------------------------------------------------------------
    // 2. Resampling to a new pixel size (only rows with a pixel_size, or --pixel_size)
    // ---------------------------------------------------------------------------------------
    def resampleMeta = { Map row ->
        [
            id            : row.id,
            zarr_output   : outputPath(row, 'resampled_output', "${row.id}_resampled.ome.zarr"),
            pixel_size    : setting(row, 'pixel_size'),
            fast          : boolSetting(row, 'fast'),
            include_groups: setting(row, 'include_groups'),
            include_labels: setting(row, 'include_labels'),
            num_workers   : setting(row, 'num_workers'),  // shared with the conversion
        ]
    }

    // the converted images, and the remote ones by address
    ch_to_resample = byId(ZARRSMITH_CONVERSION.out.zarr)
        .mix(ch_split.remote.map { id, row, input -> tuple(id, input) })
        .join(ch_rows)
        .branch { id, zarr, row ->
            resample: setting(row, 'pixel_size')
            as_is: true
        }

    ZARRSMITH_RESAMPLE(ch_to_resample.resample.map { id, zarr, row ->
        def (localImage, imageUri) = Utils.splitImageInput(zarr, noImageSentinel)
        tuple(resampleMeta(row) + [input_uri: imageUri], localImage)
    })

    // The image every later step reads: resampled, or converted.
    ch_images = byId(ZARRSMITH_RESAMPLE.out.zarr)
        .mix(ch_to_resample.as_is.map { id, zarr, row -> tuple(id, zarr) })

    // ---------------------------------------------------------------------------------------
    // 3. Tiled Cellpose-SAM, merged into one label OME-Zarr
    // ---------------------------------------------------------------------------------------
    def cellposeMeta = { Map row ->
        def physical = boolSetting(row, 'use_physical_units') ?: false
        [
            id                   : row.id,
            labels_output        : outputPath(row, 'labels_output', "${outdir}/masks/${row.id}_merged_mask.ome.zarr"),
            resolution_level     : intSetting(row, 'resolution_level') ?: 0,
            use_physical_units   : physical,
            // whole voxels of the (resampled) image, or any size with use_physical_units (e.g. 60.5 micrometers)
            tile_size_x          : Utils.parseTileSize(setting(row, 'tile_size_x'), physical, 'tile_size_x'),
            tile_size_y          : Utils.parseTileSize(setting(row, 'tile_size_y'), physical, 'tile_size_y'),
            tile_size_z          : Utils.parseTileSize(setting(row, 'tile_size_z'), physical, 'tile_size_z'),
            tile_overlap         : floatSetting(row, 'tile_overlap'),
            max_tile_voxels      : setting(row, 'max_tile_voxels'),
            tile_resize          : setting(row, 'tile_resize'),
            x_min                : floatSetting(row, 'x_min'),
            x_max                : floatSetting(row, 'x_max'),
            y_min                : floatSetting(row, 'y_min'),
            y_max                : floatSetting(row, 'y_max'),
            z_min                : floatSetting(row, 'z_min'),
            z_max                : floatSetting(row, 'z_max'),
            segmentation_channels: setting(row, 'cellpose_channels'),
            do_3D                : boolSetting(row, 'do_3D') ?: false,
            diameter             : intSetting(row, 'cellpose_diameter'),
            niter                : intSetting(row, 'cellpose_niter'),
            flow_threshold       : floatSetting(row, 'cellpose_flow_threshold'),
            cellprob_threshold   : floatSetting(row, 'cellpose_cellprob_threshold'),
            flow3D_smooth        : floatSetting(row, 'cellpose_flow3D_smooth'),  // 3D only
            min_size             : intSetting(row, 'cellpose_min_size'),          // to Cellpose via ext.args (nextflow.config)
            halo                 : floatSetting(row, 'cellpose_halo'),
            // time-lapses: timepoints per Cellpose job, and fusion jobs per batch of timepoints
            timepoints_per_job   : setting(row, 'timepoints_per_job'),
            fuse_shares          : setting(row, 'fuse_shares'),
        ]
    }

    TILED_CELLPOSE_SAM_ZARR(
        ch_images.join(ch_rows).map { id, image, row -> tuple(cellposeMeta(row), image) },
        params.label_offset_step,
        params.multicut_beta,
    )

    // The label path is the work-dir symlink; meta.zarr_output is where the store really lives.
    TILED_CELLPOSE_SAM_ZARR.out.labels.view { meta, _labels ->
        "[TILED_CELLPOSE_SAM_ZARR] ${meta.id}: final label OME-Zarr ready at ${meta.zarr_output}"
    }

    ch_labels = byId(TILED_CELLPOSE_SAM_ZARR.out.labels)

    // ---------------------------------------------------------------------------------------
    // 4. Per-cell features against the (resampled) image
    // ---------------------------------------------------------------------------------------
    def featuresMeta = { Map row ->
        [
            id                                 : row.id,
            csv_output                         : outputPath(row, 'features_output', "${outdir}/measurements/${row.id}_features.csv"),
            features_intensity_resolution_level: intSetting(row, 'intensity_resolution_level') ?: 0,
            features_labels_resolution_level   : intSetting(row, 'labels_resolution_level') ?: 0,
            features_channels                  : setting(row, 'channels'),
            features_extra_properties          : setting(row, 'extra_properties'),
            features_extra_intensity_properties: setting(row, 'extra_intensity_properties'),
            features_intensity_percentiles     : setting(row, 'intensity_percentiles'),
            features_background_radius         : setting(row, 'background_radius'),
        ]
    }

    ORGANOIDCYTE_FEATURE_EXTRACTION(
        ch_images.join(ch_labels).join(ch_rows).map { id, image, labels, row ->
            // a remote image (not resampled) is passed by address (intensity_uri), never staged
            def (localImage, imageUri) = Utils.splitImageInput(image, noImageSentinel)
            tuple(featuresMeta(row) + [intensity_uri: imageUri], localImage, labels)
        }
    )
}
