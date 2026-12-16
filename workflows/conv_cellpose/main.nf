#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// Microscopy dataset -> OME-Zarr -> (with mip: a 2D maximum-intensity projection) -> Cellpose-SAM
// labels. An image that fits one Cellpose tile is one Cellpose job; a larger one is tiled and merged
// (CELLPOSE_SAM_SEGMENTATION). See README.md.

include { CONVERSION                } from '../../modules/local/conversion/main'
include { MIP                       } from '../../modules/local/mip/main'
include { CELLPOSE_SAM_SEGMENTATION } from '../../subworkflows/local/cellpose_sam_segmentation/main'


workflow {

    def repoRootDir = workflow.projectDir.getParent().getParent()
    def noImageSentinel = file("${repoRootDir}/assets/NO_FILE")

    // Only evaluated for a row that leaves an output column blank.
    def defaultOutput = { String subdir, String fileName ->
        if (!params.outdir) {
            error "--outdir is required when a row leaves its output column blank (needed for ${fileName})"
        }
        "${file(params.outdir)}/${subdir}/${fileName}".toString()
    }

    // Absolute path from the row if given, otherwise <outdir>/<subdir>/<fileName>.
    def resolveRowOutput = { row, String column, String subdir, String fileName, String datasetId ->
        Utils.normalizeOptionalText(row[column])
            ? Utils.resolveOutput(row, column, null, datasetId)
            : defaultOutput(subdir, fileName)
    }

    def row_index = new java.util.concurrent.atomic.AtomicInteger(0)

    // Stage 1: conversion. Every output path is resolved here so a bad or missing path fails before
    // any task runs. Each stage then overrides zarr_output on the meta it consumes, so no stage writes
    // over the previous one.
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
            // the mip column, else --mip
            def mip = Utils.boolSetting(row, 'mip', params) ?: false

            def meta = row + [
                id           : dataset_id,
                mip          : mip,
                zarr_output  : resolveRowOutput(row, 'output',        'zarr',   "${dataset_id}.ome.zarr",        dataset_id),
                mip_output   : mip ? resolveRowOutput(row, 'mip_output', 'mip', "${dataset_id}_mip.ome.zarr", dataset_id) : null,
                labels_output: resolveRowOutput(row, 'labels_output', 'labels', "${dataset_id}_labels.ome.zarr", dataset_id),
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
        .branch { meta, _image ->
            mip: meta.mip
            as_is: true
        }

    // Stage 2 (rows with mip): MIP writes its own store.
    MIP(
        ch_images.mip.map { meta, zarr_path ->
            def (local_image, image_uri) = Utils.splitImageInput(zarr_path, noImageSentinel)
            tuple(meta + [zarr_output: meta.mip_output, input_uri: image_uri], local_image)
        }
    )

    // Stage 3: Cellpose-SAM, on the MIP or the image. Only the keys CELLPOSE_SAM_SEGMENTATION reads.
    def cellposeMeta = { meta ->
        def settings = Utils.cellposeSettings(meta, params)
        settings + [
            id                : meta.id,
            labels_output     : meta.labels_output,
            resolution_level  : Utils.intSetting(meta, 'resolution_level', params),
            use_physical_units: Utils.boolSetting(meta, 'use_physical_units', params) ?: false,
            do_3D             : Utils.boolSetting(meta, 'do_3D', params) ?: false,
            halo              : settings.halo != null ? settings.halo : 20.0,
        ] + ['x_min', 'x_max', 'y_min', 'y_max', 'z_min', 'z_max'].collectEntries { k -> [(k): Utils.floatSetting(meta, k, params)] } +
            // tiling, for images larger than one tile (README.md)
            ['tile_size_x', 'tile_size_y', 'tile_size_z', 'tile_overlap', 'tile_resize', 'max_tile_voxels',
             'timepoints_per_job', 'fuse_shares'].collectEntries { k -> [(k): Utils.setting(meta, k, params)] }
    }

    CELLPOSE_SAM_SEGMENTATION(
        MIP.out.zarr.mix(ch_images.as_is).map { meta, image -> tuple(cellposeMeta(meta), image) },
        params.label_offset_step,
        params.multicut_beta ?: 0.5,
    )
}
