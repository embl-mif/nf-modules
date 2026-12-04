#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// Two Cellpose-SAM segmentations of every dataset, one per stain (nuclei from DAPI, cells from
// phalloidin), and the features of both label images measured against the image. Every input
// (CZI, OME-Zarr, ...) is first converted to OME-Zarr with ZarrSmith, then resampled to an
// isotropic voxel size (0.4 by default). See README.md.

include { ZARRSMITH_CONVERSION                            } from '../../modules/local/zarrsmith_conversion/main'
include { ZARRSMITH_RESAMPLE                              } from '../../modules/local/zarrsmith_resample/main'
include { CELLPOSE_SAM_ZARR_MIF as CELLPOSE_NUCLEI        } from '../../modules/local/cellpose_sam_zarr_mif/main'
include { CELLPOSE_SAM_ZARR_MIF as CELLPOSE_CELLS         } from '../../modules/local/cellpose_sam_zarr_mif/main'
include { ZARRSMITH_FEATURE_EXTRACTION as FEATURES_NUCLEI } from '../../modules/local/zarrsmith_feature_extraction/main'
include { ZARRSMITH_FEATURE_EXTRACTION as FEATURES_CELLS  } from '../../modules/local/zarrsmith_feature_extraction/main'

workflow {
    def repoRootDir     = workflow.projectDir.getParent().getParent()
    def noImageSentinel = file("${repoRootDir}/assets/NO_FILE")
    def outdir          = file(params.outdir).toString()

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
    // An output column: an absolute path, or blank for <outdir>/<subdir>/<fileName>.
    def outputPath = { Map row, String column, String subdir, String fileName ->
        Utils.resolveOutput(row, column, "${outdir}/${subdir}/${fileName}".toString(), row.id)
    }

    // ---------------------------------------------------------------------------------------
    // Input CSV: one row per dataset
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
    // 1. Conversion to OME-Zarr: zarrsmith picks the reader (CZI, OME-Zarr, ...) from the input
    // ---------------------------------------------------------------------------------------
    def conversionColumns = ['microscope', 'scene_index', 'channel_names', 'channel_colors', 'chunk_size',
                             'max_size(MB)', 'zarr_format', 'num_levels', 'downscale_factor', 'subset',
                             'shards', 'shard_target_mb', 'shard_exclude_axes', 'num_workers', 'drop_singleton']
    // A blank output leaves the converted OME-Zarr in the work directory (<dataset_id>.ome.zarr):
    // only the resampled image is kept.
    def conversionMeta = { Map row ->
        [id: row.id, zarr_output: Utils.resolveOutput(row, 'output', null, row.id)] +
            conversionColumns.collectEntries { key -> [(key): setting(row, key)] }.findAll { key, value -> value != null }
    }

    ZARRSMITH_CONVERSION(ch_input.map { id, row, input -> tuple(conversionMeta(row), input) })

    // ---------------------------------------------------------------------------------------
    // 2. Resampling to an isotropic voxel size: pixel_size, in the units of the dataset (micrometer)
    // ---------------------------------------------------------------------------------------
    def resampleMeta = { Map row ->
        def pixelSize = setting(row, 'pixel_size')
        if (!pixelSize) {
            error "${row.id}: no pixel_size (the voxel size to resample to)"
        }
        [
            id         : row.id,
            pixel_size : pixelSize,
            zarr_output: outputPath(row, 'resampled_output', 'resampled', "${row.id}_resampled.ome.zarr"),
        ]
    }

    ZARRSMITH_RESAMPLE(
        ZARRSMITH_CONVERSION.out.zarr
            .map { meta, zarr -> tuple(meta.id, zarr) }
            .join(ch_rows)
            .map { id, zarr, row -> tuple(resampleMeta(row), zarr) }
    )

    // [id, image, row]: the resampled image, which is segmented and measured
    ch_images = ZARRSMITH_RESAMPLE.out.zarr
        .map { meta, zarr -> tuple(meta.id, zarr) }
        .join(ch_rows)

    // ---------------------------------------------------------------------------------------
    // 3. Cellpose-SAM, once per segmentation: nuclei_* and cells_* columns
    // ---------------------------------------------------------------------------------------
    def cellposeMeta = { Map row, String seg ->
        def key = { String name -> "${seg}_${name}".toString() }
        def channels = setting(row, key('channels'))
        if (!channels) {
            error "${row.id}: no ${key('channels')} (the channel index to segment, from 0)"
        }
        Utils.parseIndexList(channels, key('channels'))   // fails early on anything but indices
        [
            id                   : row.id,
            zarr_output          : outputPath(row, key('labels_output'), 'labels', "${row.id}_${seg}.ome.zarr"),
            segmentation_channels: channels,
            resolution_level     : intSetting(row, key('resolution_level')) ?: 0,
            do_3D                : boolSetting(row, key('do_3D')) ?: false,
            diameter             : floatSetting(row, key('diameter')),
            niter                : intSetting(row, key('niter')),
            flow_threshold       : floatSetting(row, key('flow_threshold')),
            cellprob_threshold   : floatSetting(row, key('cellprob_threshold')),
            flow3D_smooth        : floatSetting(row, key('flow3D_smooth')),
            // Passed as ext.args (nextflow.config): the module has no input for them.
            stitch_threshold     : floatSetting(row, key('stitch_threshold')),
            min_size             : intSetting(row, key('min_size')),
        ]
    }
    def cellposeInputs = { String seg ->
        ch_images.map { id, image, row ->
            def (localImage, imageUri) = Utils.splitImageInput(image, noImageSentinel)
            tuple(cellposeMeta(row, seg), localImage, imageUri)
        }
    }

    ch_cellpose_model = Channel.value(
        params.cellpose_model_path
            ? file(params.cellpose_model_path, checkIfExists: true)
            : file("${repoRootDir}/assets/NO_MODEL_FILE")
    )

    CELLPOSE_NUCLEI(cellposeInputs('nuclei'), ch_cellpose_model)
    CELLPOSE_CELLS(cellposeInputs('cells'), ch_cellpose_model)

    // ---------------------------------------------------------------------------------------
    // 4. Features of each label image, against every channel of the image
    // ---------------------------------------------------------------------------------------
    // The labels have the voxel size of the level they were segmented at, so their level 0
    // is measured against that level of the image.
    def featuresMeta = { Map row, String seg ->
        [
            id                                  : row.id,
            csv_output                          : outputPath(row, "${seg}_features_output".toString(), 'measurements',
                                                             "${row.id}_${seg}_features.csv"),
            features_intensity_resolution_level : intSetting(row, "${seg}_resolution_level".toString()) ?: 0,
            features_labels_resolution_level    : 0,
            features_channels                   : setting(row, 'features_channels'),
            features_extra_properties           : setting(row, 'features_extra_properties'),
            features_extra_intensity_properties : setting(row, 'features_extra_intensity_properties'),
        ]
    }
    def featuresInputs = { ch_labels, String seg ->
        ch_images
            .join(ch_labels.map { meta, labels -> tuple(meta.id, labels) })
            .map { id, image, row, labels -> tuple(featuresMeta(row, seg), image, labels) }
    }

    FEATURES_NUCLEI(featuresInputs(CELLPOSE_NUCLEI.out.labels, 'nuclei'))
    FEATURES_CELLS(featuresInputs(CELLPOSE_CELLS.out.labels, 'cells'))
}
