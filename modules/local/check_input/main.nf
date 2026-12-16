process CHECK_INPUT {
    tag "$meta.id"
    label 'process_low'

    // ZarrSmith's reader (the release of the other ZarrSmith modules): the image
    // params.zarrsmith_container when a container engine is enabled, otherwise the conda environment
    // in environment.yml (see TILE_CONSTRUCTOR). Reads the metadata only, never the pixels.
    container (params.zarrsmith_conda ? null : params.zarrsmith_container)
    conda     ((workflow.containerEngine && !params.zarrsmith_conda) ? null : "${moduleDir}/environment.yml")

    input:
    tuple val(meta), path(local_image), val(image_uri)

    output:
    // `use`: read the image as it is; `convert`: CONVERSION writes a copy first, for REASON
    tuple val(meta), env('VERDICT'), env('REASON')      , emit: verdict
    tuple val(meta), path("${meta.id}_input_check.json"), emit: report

    when:
    task.ext.when == null || task.ext.when

    script:
    def image = image_uri ?: local_image
    def levels = (meta.check_levels ?: []).collect { it as int }.unique()
    // the channel columns (indices, `;`, `,` or space-separated) as one list
    def channels = (meta.check_channels ?: []).findAll { Utils.normalizeOptionalText(it) }
        .collectMany { it.toString().trim().split(/[\s,;]+/) as List }.findAll { it }
    def tileSize = ['y', 'x'].findAll { meta["check_tile_size_${it}"] }
        .collect { "${it}=${meta["check_tile_size_${it}"]}" }.join(';')
    def storage_options_arg = Utils.storageOptionsArg(params.get('storage_options'))
    def report = "${meta.id}_input_check.json"
    // A remote store is read in place, and convert = never makes no copy: a `convert` verdict is
    // then an error, saying why.
    def noConvert = image_uri ? 'a remote store, read in place' : (meta.convert == 'never' ? 'convert = never' : '')
    """
    if zarrsmith check -h >/dev/null 2>&1; then
        # `zarrsmith check`: exit status 0 use, 3 convert, 4 refuse (it prints why); anything else is an error
        status=0
        zarrsmith check \\
            -i ${Utils.shellQuote(image)} \\
            -r ${report} \\
            ${levels ? "-lv ${levels.join(' ')}" : ''} \\
            ${channels ? "-ch ${channels.collect { Utils.shellQuote(it) }.join(' ')}" : ''} \\
            ${tileSize ? "-ts ${Utils.shellQuote(tileSize)}" : ''} \\
            ${storage_options_arg} || status=\$?
        case \$status in
            0) VERDICT=use ;;
            3) VERDICT=convert ;;
            4) echo "${meta.id}: ${meta.source ?: image} cannot be used (see above)." >&2; exit 1 ;;
            *) exit \$status ;;
        esac
        REASON=\$(python -c 'import json, sys; print("; ".join(json.load(open(sys.argv[1]))["reasons"]))' ${report})
        if [ "\$VERDICT" = convert ] && [ -n ${Utils.shellQuote(noConvert)} ]; then
            echo "${meta.id}: ${meta.source ?: image} cannot be used as it is (\$REASON), and it is not converted (${noConvert})." >&2
            exit 1
        fi
        checked=1
    fi
    # ZarrSmith releases before `zarrsmith check` (0.7.1): the same check, from the script of this
    # module. Remove it, and resources/, once the modules pin a release with `zarrsmith check`.
    if [ -z "\${checked:-}" ]; then
    check_ome_zarr_input.py \\
        --image ${Utils.shellQuote(image)} \\
        --id ${Utils.shellQuote(meta.id)} \\
        ${meta.source ? "--source ${Utils.shellQuote(meta.source)}" : ''} \\
        --verdict verdict.txt \\
        --report ${meta.id}_input_check.json \\
        ${levels ? "--levels ${levels.join(' ')}" : ''} \\
        ${channels ? "--channels ${channels.collect { Utils.shellQuote(it) }.join(' ')}" : ''} \\
        ${meta.check_tile_size_y ? "--tile-size-y ${meta.check_tile_size_y}" : ''} \\
        ${meta.check_tile_size_x ? "--tile-size-x ${meta.check_tile_size_x}" : ''} \\
        ${noConvert ? "--no-convert --no-convert-reason ${Utils.shellQuote(noConvert)}" : ''} \\
        ${storage_options_arg}
    VERDICT=\$(cat verdict.txt)
    REASON=\$(python -c 'import json, sys; print("; ".join(json.load(open(sys.argv[1]))["reasons"]))' ${report})
    fi
    """

    stub:
    // For tests: the verdict from the metadata text only, `use` when the store has OME multiscales
    // metadata (zarr.json, or .zattrs for NGFF 0.4), else `convert`.
    def image = image_uri ?: local_image
    """
    if [ -n "${image_uri ?: ''}" ] || grep -q '"multiscales"' "${image}/zarr.json" "${image}/.zattrs" 2>/dev/null; then
        VERDICT=use; REASON=''
    else
        VERDICT=convert; REASON='no OME-NGFF multiscales metadata (stub)'
    fi
    echo "{\\"dataset_id\\": \\"${meta.id}\\", \\"verdict\\": \\"\$VERDICT\\"}" > ${meta.id}_input_check.json
    """
}
