include { CHECK_INPUT } from '../../../modules/local/check_input/main'
include { CONVERSION  } from '../../../modules/local/conversion/main'

/*
 * The images of an input CSV (one dataset per row), ready for the later steps of a workflow.
 *
 * Every row gets an id (its dataset_id, else <input name>_<row number>). Then, by its `convert`
 * column (else --convert, else `auto`):
 *
 *   auto    An OME-Zarr input (local, or remote at https://, s3://, gs://) is used as it is when
 *           CHECK_INPUT finds that ZarrSmith reads it, from its metadata only. A row that
 *           sets a conversion column that changes the data (subset, chunk_size, channel_names,
 *           num_levels, shards, ...: CHANGE_COLUMNS, or drop_singleton = true) asks for a changed
 *           copy, and a local input is then converted. Any other input (a microscope file) is
 *           converted.
 *   always  A local input is converted, even an OME-Zarr that could be used as it is.
 *   never   An OME-Zarr input is used as it is, if the check passes; anything else is an error.
 *
 * A remote OME-Zarr is never converted: it is read in place by every later step and goes on as its
 * address (a String), never staged. The check stops the run, with what to change, for inputs that
 * no conversion would fix: a plate, well or bioformats2raw root instead of an image, labels, or a
 * resolution level or channel index the row asks for that the image does not have.
 *
 * Conversions use the row's conversion columns (else the run's --<column>, else ZarrSmith's
 * default) and write to its `output` column (default <id>.ome.zarr). Nothing is ever written into
 * an input.
 *
 * Settings of a row (here and in the workflows): Utils.setting(row, key, params).
 */

workflow PREPARE_IMAGES {

    take:
    ch_input_csv   // the input CSV (a path)

    main:

    // The conversion columns that change the data: a row (or run) that sets one asks for a changed
    // copy. microscope (which reader) and num_workers (speed) do not, and drop_singleton only when true.
    def CHANGE_COLUMNS = ['scene_index', 'channel_names', 'channel_colors', 'chunk_size', 'max_size(MB)',
                          'zarr_format', 'num_levels', 'downscale_factor', 'subset', 'shards', 'shard_target_mb',
                          'shard_exclude_axes']
    def CONVERT_MODES = ['auto', 'always', 'never']
    def repoRootDir = moduleDir.parent.parent.parent
    def noImageSentinel = file("${repoRootDir}/assets/NO_FILE")

    def conversionColumns = ['microscope', 'num_workers', 'drop_singleton'] + CHANGE_COLUMNS
    def conversionMeta = { Map row ->
        [id: row.id, zarr_output: Utils.resolveOutput(row, 'output', "${row.id}.ome.zarr", row.id)] +
            conversionColumns.collectEntries { key -> [(key): Utils.setting(row, key, params)] }
                .findAll { key, value -> value != null }
    }
    // the conversion columns of a row that change the data
    def changesAsked = { Map row ->
        CHANGE_COLUMNS.findAll { key -> Utils.setting(row, key, params) != null } +
            (Utils.boolSetting(row, 'drop_singleton', params) ? ['drop_singleton'] : [])
    }
    // what the later steps read, for the check: levels, channel indices and tile sizes (in voxels)
    def voxels = { Map row, String key ->
        def value = Utils.setting(row, key, params)
        (value && !Utils.boolSetting(row, 'use_physical_units', params) && value ==~ /\d+(\.0+)?/) ?
            (value as BigDecimal).intValue() : null
    }
    def checkMeta = { Map row, String mode, def input ->
        [
            id               : row.id,
            source           : input.toString(),   // for the messages: where the image really is
            convert          : mode,
            check_levels     : ['resolution_level', 'intensity_resolution_level']
                                   .collect { key -> Utils.intSetting(row, key, params) ?: 0 },
            check_channels   : ['cellpose_channels', 'channels']
                                   .collect { key -> Utils.setting(row, key, params) }.findAll { it },
            check_tile_size_y: voxels(row, 'tile_size_y'),
            check_tile_size_x: voxels(row, 'tile_size_x'),
        ]
    }
    // a local OME-Zarr: a folder with Zarr metadata (zarr.json for zarr v3, .zattrs/.zgroup for v2)
    def isLocalZarr = { input ->
        input.isDirectory() && ['zarr.json', '.zattrs', '.zgroup'].any { input.resolve(it).exists() }
    }

    def rowIndex = new java.util.concurrent.atomic.AtomicInteger(0)
    ch_input = ch_input_csv
        .splitCsv(header: true)
        .map { row ->
            def index  = rowIndex.getAndIncrement()
            def remote = Utils.remoteInput(Utils.requireColumnValue(row, 'input'))
            def input  = remote ?: file(row.input, checkIfExists: true)
            def name   = remote ? Utils.remoteName(remote) : input.simpleName
            def id     = Utils.normalizeOptionalText(row.dataset_id) ?: "${name}_${index + 1}".toString()
            def mode   = (Utils.setting(row, 'convert', params) ?: 'auto').toLowerCase()
            if (!(mode in CONVERT_MODES)) {
                throw new IllegalArgumentException(
                    "${id}: convert is '${mode}': use ${CONVERT_MODES.join(', ')} (or leave it blank for auto).")
            }
            def isZarr  = remote != null || isLocalZarr(input)
            def changes = changesAsked(row)
            def route
            if (remote) {
                if (mode == 'always') {
                    throw new IllegalArgumentException(
                        "${id}: convert is 'always', but ${remote} is remote: remote OME-Zarr stores are read " +
                        "in place, not converted. Copy it to a local path to convert it.")
                }
                if (changes) {
                    log.warn "[PREPARE_IMAGES] ${id}: ${changes.join(', ')} ignored: ${remote} is remote, read in " +
                             "place and not converted"
                }
                route = 'check'
            } else if (!isZarr) {
                if (mode == 'never') {
                    throw new IllegalArgumentException(
                        "${id}: convert is 'never', but ${input} is not an OME-Zarr: it must be converted.")
                }
                route = 'convert'
                log.info "[PREPARE_IMAGES] ${id}: converted (not an OME-Zarr)"
            } else if (mode == 'always' || (mode == 'auto' && changes)) {
                route = 'convert'
                log.info "[PREPARE_IMAGES] ${id}: converted (" +
                         (mode == 'always' ? 'convert = always' : "the row sets ${changes.join(', ')}") + ")"
            } else {
                if (mode == 'never' && changes) {
                    log.warn "[PREPARE_IMAGES] ${id}: ${changes.join(', ')} ignored: convert is 'never'"
                }
                route = 'check'
            }
            tuple(id, row + [id: id, remote_input: remote != null, convert: mode], input, route)
        }

    ch_route = ch_input.branch { id, row, input, route ->
        check: route == 'check'
        convert: true
    }

    // OME-Zarr inputs: used as they are, unless the check finds that ZarrSmith cannot read them
    CHECK_INPUT(ch_route.check.map { id, row, input, route ->
        def (localImage, imageUri) = Utils.splitImageInput(input, noImageSentinel)
        tuple(checkMeta(row, row.convert, input), localImage, imageUri)
    })
    ch_checked = CHECK_INPUT.out.verdict
        .map { meta, verdict, reason -> tuple(meta.id, verdict, reason) }
        .join(ch_route.check.map { id, row, input, route -> tuple(id, row, input) })
        .branch { id, verdict, reason, row, input ->
            use: verdict == 'use'
            convert: true
        }
    ch_used = ch_checked.use.map { id, verdict, reason, row, input ->
        log.info "[PREPARE_IMAGES] ${id}: used as it is${row.remote_input ? ', read in place' : ''}"
        tuple(id, input)
    }
    ch_convert_checked = ch_checked.convert.map { id, verdict, reason, row, input ->
        log.info "[PREPARE_IMAGES] ${id}: converted (${reason ?: 'the check found ZarrSmith cannot read it as it is'})"
        tuple(conversionMeta(row), input)
    }

    CONVERSION(
        ch_route.convert.map { id, row, input, route -> tuple(conversionMeta(row), input) }
            .mix(ch_convert_checked)
    )

    emit:
    // [id, image]: the image as it is or converted (a path), or a remote one by address (a String)
    images   = CONVERSION.out.zarr
        .map { meta, zarr -> tuple(meta.id, zarr) }
        .mix(ch_used)
    // [id, row]: the CSV row of every dataset, with its id
    rows     = ch_input.map { id, row, input, route -> tuple(id, row) }
    // [id, report]: what the check found for each OME-Zarr input (verdict, reasons, layout)
    checks   = CHECK_INPUT.out.report.map { meta, report -> tuple(meta.id, report) }
    versions = CONVERSION.out.versions
}
