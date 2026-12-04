#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// Two Cellpose-SAM segmentations of every dataset, one per stain (nuclei from DAPI, cells from
// phalloidin). Every input (CZI, OME-Zarr, ...) is converted to OME-Zarr with ZarrSmith, with a
// pyramid (3 levels, factor 2 by default), and resampled once to isotropic voxels (0.4 by
// default), which keeps that pyramid: 0.4, 0.8 and 1.6.
// Tiled Cellpose segments a coarser level (level 1: 0.8 by default); its labels are brought to
// the voxel size and pyramid of the image, measured, and the objects touching the image border
// are dropped. Both the labels of every object and the filtered ones are saved. See README.md.

include { ZARRSMITH_CONVERSION                            } from '../../modules/local/zarrsmith_conversion/main'
include { ZARRSMITH_RESAMPLE as RESAMPLE_IMAGE            } from '../../modules/local/zarrsmith_resample/main'
include { TILED_CELLPOSE_SAM_ZARR as TILED_NUCLEI         } from '../../subworkflows/local/tiled_cellpose_sam_zarr/main'
include { TILED_CELLPOSE_SAM_ZARR as TILED_CELLS          } from '../../subworkflows/local/tiled_cellpose_sam_zarr/main'
include { ZARRSMITH_RESAMPLE as RESAMPLE_NUCLEI_LABELS    } from '../../modules/local/zarrsmith_resample/main'
include { ZARRSMITH_RESAMPLE as RESAMPLE_CELLS_LABELS     } from '../../modules/local/zarrsmith_resample/main'
include { ZARRSMITH_PYRAMID as PYRAMID_NUCLEI_LABELS      } from '../../modules/local/zarrsmith_pyramid/main'
include { ZARRSMITH_PYRAMID as PYRAMID_CELLS_LABELS       } from '../../modules/local/zarrsmith_pyramid/main'
include { ZARRSMITH_FEATURE_EXTRACTION as FEATURES_NUCLEI } from '../../modules/local/zarrsmith_feature_extraction/main'
include { ZARRSMITH_FEATURE_EXTRACTION as FEATURES_CELLS  } from '../../modules/local/zarrsmith_feature_extraction/main'
include { ZARRSMITH_FILTER as BORDER_NUCLEI               } from '../../modules/local/zarrsmith_filter/main'
include { ZARRSMITH_FILTER as BORDER_CELLS                } from '../../modules/local/zarrsmith_filter/main'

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
    // An output column: an absolute path, or blank for <outdir>/<subdir>/<fileName>.
    def outputPath = { Map row, String column, String subdir, String fileName ->
        Utils.resolveOutput(row, column, "${outdir}/${subdir}/${fileName}".toString(), row.id)
    }
    // <seg>_<kind>_labels_output and <seg>_<kind>_features_output, kind 'all' or 'filt'.
    // Every label image ends with _labels.ome.zarr.
    def labelsPath = { Map row, String seg, String kind ->
        def column = "${seg}_${kind}_labels_output".toString()
        def path = outputPath(row, column, 'labels', "${row.id}_${seg}_${kind}_labels.ome.zarr")
        if (!path.toString().endsWith('_labels.ome.zarr')) {
            error "${row.id}: ${column} must end with _labels.ome.zarr: ${path}"
        }
        path
    }
    def featuresPath = { Map row, String seg, String kind ->
        outputPath(row, "${seg}_${kind}_features_output".toString(), 'measurements', "${row.id}_${seg}_${kind}_features.csv")
    }
    // The labels get the image's pyramid: the num_levels and downscale_factor of the conversion.
    def pyramidMeta = { Map row ->
        [num_levels: setting(row, 'num_levels'), downscale_factor: setting(row, 'downscale_factor')]
    }
    def byId = { ch -> ch.map { meta, file -> tuple(meta.id, file) } }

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
    // A blank output leaves the converted OME-Zarr in the work directory (<dataset_id>.ome.zarr).
    // Its pyramid (num_levels, downscale_factor) is the one the resampled image keeps.
    def conversionMeta = { Map row ->
        [id: row.id, zarr_output: Utils.resolveOutput(row, 'output', null, row.id)] +
            conversionColumns.collectEntries { key -> [(key): setting(row, key)] }.findAll { key, value -> value != null }
    }

    ZARRSMITH_CONVERSION(ch_input.map { id, row, input -> tuple(conversionMeta(row), input) })

    // ---------------------------------------------------------------------------------------
    // 2. One resampling of the full-resolution image to isotropic voxels (pixel_size). zarrsmith
    //    resample keeps the levels and the factor of the converted image's pyramid, each level
    //    resampled from level 0 (linear, anti-aliased).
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

    RESAMPLE_IMAGE(byId(ZARRSMITH_CONVERSION.out.zarr).join(ch_rows).map { id, zarr, row -> tuple(resampleMeta(row), zarr) })

    // [id, image, row]: the saved image, with its pyramid
    ch_images = byId(RESAMPLE_IMAGE.out.zarr).join(ch_rows)

    // ---------------------------------------------------------------------------------------
    // 3. Tiled Cellpose-SAM, once per segmentation (nuclei_* and cells_* columns), on the level
    //    <seg>_resolution_level of the image. The fused labels follow the image's pyramid from
    //    that level on: their level 0 is that level's grid.
    // ---------------------------------------------------------------------------------------
    def tilingKeys = ['tile_size_x', 'tile_size_y', 'tile_size_z', 'tile_overlap', 'halo', 'max_tile_voxels']
    def cellposeMeta = { Map row, String seg ->
        def key = { String name -> "${seg}_${name}".toString() }
        def channels = setting(row, key('channels'))
        if (!channels) {
            error "${row.id}: no ${key('channels')} (the channel index to segment, from 0)"
        }
        Utils.parseIndexList(channels, key('channels'))   // fails early on anything but indices
        [
            id                   : row.id,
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
            use_physical_units   : false,
            // labels_output left out: the fused labels stay in the work directory.
        ] + tilingKeys.collectEntries { k -> [(k): setting(row, k)] }.findAll { k, v -> v != null }
    }
    def cellposeInputs = { String seg -> ch_images.map { id, image, row -> tuple(cellposeMeta(row, seg), image) } }
    def labelOffsetStep = params.label_offset_step ?: 100000
    def multicutBeta    = params.multicut_beta ?: 0.5

    TILED_NUCLEI(cellposeInputs('nuclei'), labelOffsetStep, multicutBeta)
    TILED_CELLS(cellposeInputs('cells'), labelOffsetStep, multicutBeta)

    // ---------------------------------------------------------------------------------------
    // 4. The labels to the image's voxel size (nearest neighbour) and pyramid: the labels of
    //    every object, saved as <seg>_all_labels. The fused labels start at the segmented level,
    //    so they have fewer levels than the image; zarrsmith pyramid rebuilds all of them from
    //    level 0 (zarrsmith resample keeps the fused labels' count).
    // ---------------------------------------------------------------------------------------
    def labelsResampleInputs = { ch_labels, String seg ->
        byId(ch_labels).join(ch_rows).map { id, labels, row ->
            tuple([id: id, pixel_size: setting(row, 'pixel_size'), zarr_output: labelsPath(row, seg, 'all')], labels)
        }
    }
    RESAMPLE_NUCLEI_LABELS(labelsResampleInputs(TILED_NUCLEI.out.labels, 'nuclei'))
    RESAMPLE_CELLS_LABELS(labelsResampleInputs(TILED_CELLS.out.labels, 'cells'))

    def labelsPyramidInputs = { ch_labels ->
        byId(ch_labels).join(ch_rows).map { id, labels, row -> tuple([id: id] + pyramidMeta(row), labels, '') }
    }
    PYRAMID_NUCLEI_LABELS(labelsPyramidInputs(RESAMPLE_NUCLEI_LABELS.out.zarr))
    PYRAMID_CELLS_LABELS(labelsPyramidInputs(RESAMPLE_CELLS_LABELS.out.zarr))

    // [id, labels]: every object, on the grid of the image's level 0
    ch_nuclei_labels = byId(PYRAMID_NUCLEI_LABELS.out.zarr)
    ch_cells_labels  = byId(PYRAMID_CELLS_LABELS.out.zarr)

    // ---------------------------------------------------------------------------------------
    // 5. Features of every object against every channel, both at level 0: <seg>_all_features
    // ---------------------------------------------------------------------------------------
    def featuresMeta = { Map row, String seg ->
        [
            id                                  : row.id,
            csv_output                          : featuresPath(row, seg, 'all'),
            features_intensity_resolution_level : 0,
            features_labels_resolution_level    : 0,
            features_channels                   : setting(row, 'features_channels'),
            features_extra_properties           : setting(row, 'features_extra_properties'),
            features_extra_intensity_properties : setting(row, 'features_extra_intensity_properties'),
        ]
    }
    def featuresInputs = { ch_labels, String seg ->
        ch_images.join(ch_labels).map { id, image, row, labels -> tuple(featuresMeta(row, seg), image, labels) }
    }

    FEATURES_NUCLEI(featuresInputs(ch_nuclei_labels, 'nuclei'))
    FEATURES_CELLS(featuresInputs(ch_cells_labels, 'cells'))

    // ---------------------------------------------------------------------------------------
    // 6. Drop the objects touching the image border: zarrsmith filter-labels keeps the rows whose
    //    bounding box stays off every face of the image, zeroes the other objects on every
    //    pyramid level and renumbers the kept ones 1..N (original_label keeps the old label):
    //    <seg>_filt_labels and <seg>_filt_features
    // ---------------------------------------------------------------------------------------
    // Spatial size of level 0 of an OME-Zarr image, in the order of the bbox columns.
    def spatialShape = { zarrPath ->
        def slurp = { p -> new groovy.json.JsonSlurper().parse(p.toFile()) }
        def ms, shape
        if (zarrPath.resolve('zarr.json').exists()) {           // Zarr v3, NGFF 0.5
            def attrs = slurp(zarrPath.resolve('zarr.json')).attributes
            ms = (attrs.ome ?: attrs).multiscales[0]
            shape = slurp(zarrPath.resolve(ms.datasets[0].path).resolve('zarr.json')).shape
        } else {                                                 // Zarr v2, NGFF 0.4
            ms = slurp(zarrPath.resolve('.zattrs')).multiscales[0]
            shape = slurp(zarrPath.resolve(ms.datasets[0].path).resolve('.zarray')).shape
        }
        ms.axes.findIndexValues { it.type == 'space' }.collect { shape[it as int] as long }
    }
    // bbox-i is the first index along spatial axis i, bbox-(i+n) one past the last (scikit-image).
    // An axis of size 1 (a single plane) has no border to drop.
    def borderFilters = { List<Long> shape ->
        def n = shape.size()
        (0..<n).findAll { i -> shape[i] > 1 }
            .collectMany { i -> ["bbox-${i}:1:", "bbox-${i + n}::${shape[i] - 1}"] }
            .join(';')
    }
    // The upsampled labels can be one voxel off the image along an axis (when the image's level-0
    // size is odd), and zarrsmith measure keeps to the overlap of the two, so the bounding boxes
    // stop at the smaller grid: the border is that one.
    def borderInputs = { ch_labels, ch_csv, String seg ->
        ch_labels
            .join(byId(ch_csv))
            .join(ch_images)
            .map { id, labels, csv, image, row ->
                def labelShape = spatialShape(labels)
                def imageShape = spatialShape(image)
                def shape = (0..<labelShape.size()).collect { i -> Math.min(labelShape[i], imageShape[i]) }
                def meta = [
                    id               : id,
                    zarr_output      : labelsPath(row, seg, 'filt'),
                    csv_output       : featuresPath(row, seg, 'filt'),
                    filter_properties: borderFilters(shape),
                ]
                tuple(meta, labels, csv)
            }
    }

    BORDER_NUCLEI(borderInputs(ch_nuclei_labels, FEATURES_NUCLEI.out.csv, 'nuclei'))
    BORDER_CELLS(borderInputs(ch_cells_labels, FEATURES_CELLS.out.csv, 'cells'))
}
