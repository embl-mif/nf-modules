include { ZARRSMITH_CONVERSION } from '../../../modules/local/zarrsmith_conversion/main'

/*
 * The images of an input CSV (one dataset per row), ready for the later steps of a workflow.
 *
 * Every row gets an id (its dataset_id, else <input name>_<row number>). A remote OME-Zarr input
 * (https://, s3://, gs://) is read in place by every later step: it is not converted and not staged,
 * and goes on as its address (a String). Any other input (a microscope file or a local OME-Zarr) is
 * converted by ZARRSMITH_CONVERSION, with the conversion columns of its row (else the run's
 * --<column>, else ZarrSmith's default), to its `output` column (default <id>.ome.zarr).
 *
 * Settings of a row (here and in the workflows): Utils.setting(row, key, params).
 */
workflow PREPARE_IMAGES {

    take:
    ch_input_csv   // the input CSV (a path)

    main:

    def conversionColumns = ['microscope', 'scene_index', 'channel_names', 'channel_colors', 'chunk_size',
                             'max_size(MB)', 'zarr_format', 'num_levels', 'downscale_factor', 'subset',
                             'shards', 'shard_target_mb', 'shard_exclude_axes', 'num_workers', 'drop_singleton']
    def conversionMeta = { Map row ->
        [id: row.id, zarr_output: Utils.resolveOutput(row, 'output', "${row.id}.ome.zarr", row.id)] +
            conversionColumns.collectEntries { key -> [(key): Utils.setting(row, key, params)] }
                .findAll { key, value -> value != null }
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
            tuple(id, row + [id: id, remote_input: remote != null], input)
        }

    ch_split = ch_input.branch { id, row, input ->
        remote: row.remote_input
        local: true
    }

    ZARRSMITH_CONVERSION(ch_split.local.map { id, row, input -> tuple(conversionMeta(row), input) })

    emit:
    // [id, image]: the converted image (a path), or a remote one by address (a String)
    images   = ZARRSMITH_CONVERSION.out.zarr
        .map { meta, zarr -> tuple(meta.id, zarr) }
        .mix(ch_split.remote.map { id, row, input -> tuple(id, input) })
    // [id, row]: the CSV row of every dataset, with its id
    rows     = ch_input.map { id, row, input -> tuple(id, row) }
    versions = ZARRSMITH_CONVERSION.out.versions
}
