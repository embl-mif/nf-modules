#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { CONVERSION                    } from '../../modules/local/conversion/main'
include { MIP                           } from '../../modules/local/mip/main'
include { CELLPOSE_SAM_TWO_PASS         } from '../../subworkflows/local/cellpose_sam_two_pass/main'

workflow {
    def repoRootDir = workflow.projectDir.getParent().getParent()

    def defaultOutput = { String subdir, String fileName ->
        if (!params.outdir) {
            error "--outdir is required when a row leaves its output column blank (needed for ${fileName})"
        }
        "${file(params.outdir)}/${subdir}/${fileName}".toString()
    }

    def resolveRowOutput = { row, String column, String subdir, String fileName, String datasetId ->
        Utils.normalizeOptionalText(row[column])
            ? Utils.resolveOutput(row, column, null, datasetId)
            : defaultOutput(subdir, fileName)
    }

    def resolveIntermediate = { row, String column, String datasetId ->
        Utils.normalizeOptionalText(row[column])
            ? Utils.resolveOutput(row, column, null, datasetId)
            : null
    }

    def resolveConvertedOutput = { row, String datasetId ->
        Utils.normalizeOptionalText(row.output)
            ? Utils.resolveOutput(row, 'output', null, datasetId)
            : (params.outdir ? "${file(params.outdir)}/zarr/${datasetId}.ome.zarr".toString() : null)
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
                id               : dataset_id,
                zarr_output      : resolveConvertedOutput(row, dataset_id),
                mip_output       : resolveIntermediate(row, 'mip_output', dataset_id),
                seed_output      : resolveIntermediate(row, 'seed_output', dataset_id),
                features_output  : resolveRowOutput(row, 'features_output',   'measurements', "${dataset_id}_features.csv",             dataset_id),
                filter_output    : resolveIntermediate(row, 'filter_output', dataset_id),
                filter_csv_output: resolveRowOutput(row, 'filter_csv_output', 'filtered',    "${dataset_id}_filtered_labels.csv",       dataset_id),
                clean_output     : resolveIntermediate(row, 'clean_output', dataset_id),
                labels_output    : resolveRowOutput(row, 'labels_output',     'labels',      "${dataset_id}_labels.ome.zarr",           dataset_id),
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

    MIP(
        ch_images.map { meta, zarr_path ->
            def (local_image, image_uri) = Utils.splitImageInput(zarr_path, noImageSentinel)
            tuple(meta + [zarr_output: meta.mip_output, input_uri: image_uri], local_image)
        }
    )

    ch_mip = MIP.out.zarr

    // Seed segmentation, measured and filtered, the channel cleaned to the kept seeds, final segmentation
    CELLPOSE_SAM_TWO_PASS(ch_mip, params.label_offset_step, params.multicut_beta ?: 0.5)
}
