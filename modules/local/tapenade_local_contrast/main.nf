// A sample-sheet value that is set: not blank, and not one of the words used for "not set".
def isPresent(value) {
    value != null &&
        value.toString().trim() &&
        !['-1', 'none', 'null', 'nan'].contains(value.toString().trim().toLowerCase())
}

// The command-line options of the meta keys that are set ([key: '--option']), each with its quoted value.
def presentOptions(meta, Map options) {
    options.findAll { key, option -> isPresent(meta[key]) }
        .collectMany { key, option -> [option, Utils.shellQuote(meta[key].toString().trim())] }
}

process TAPENADE_LOCAL_CONTRAST {
    tag "${meta.id}"
    label 'process_medium'
    // tapenade 1.0.2 (local_contrast_enhancement) + ZarrSmith 0.7.1 (core), from the conda
    // environment in environment.yml only: there is no image with tapenade. The file is the same
    // as TAPENADE_MASK's, so both use one environment.
    conda "${moduleDir}/environment.yml"

    input:
    // mask_zarr: a label image of the same image (e.g. TAPENADE_MASK), staged apart in case both
    // stores have the same name.
    tuple val(meta), path(input_zarr), path(mask_zarr, stageAs: 'mask/*')

    output:
    tuple val(meta), path(output_zarr_link), emit: zarr
    path "versions.yml"                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    output_zarr = meta.zarr_output ?: "${meta.id}_enhanced.ome.zarr"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_zarr_link = new File(output_zarr.toString()).name

    def args = task.ext.args ?: ''

    // The channel to enhance, by name or index; a channel called DAPI unless the row says otherwise.
    def channel = isPresent(meta.contrast_channel) ? meta.contrast_channel.toString().trim() : 'DAPI'

    def commandParts = [
        'tapenade_local_contrast.py',
        '--input', Utils.shellQuote(input_zarr),
        '--mask', Utils.shellQuote(mask_zarr),
        '--output', Utils.shellQuote(output_zarr),
        '--channel', Utils.shellQuote(channel)
    ]

    commandParts.addAll(presentOptions(meta, [
        contrast_resolution_level : '--level',
        contrast_box_size         : '--box_size',
        contrast_perc_low         : '--perc_low',
        contrast_perc_high        : '--perc_high',
        contrast_suffix           : '--suffix'
    ]))

    def command = commandParts.join(' ')

    """
    mkdir -p "\$(dirname ${Utils.shellQuote(output_zarr)})"

    ${command} ${args}

    if [ ! -e ${Utils.shellQuote(output_zarr)}/zarr.json ] && [ ! -e ${Utils.shellQuote(output_zarr)}/.zgroup ]; then
        echo "ERROR: expected zarr store not found: ${output_zarr}" >&2
        exit 1
    fi

    ${Utils.shellLinkOutput(output_zarr)}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        tapenade: \$(python -c 'from importlib.metadata import version; print(version("tapenade"))' 2>/dev/null || echo "unknown")
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """

    stub:
    output_zarr = meta.zarr_output ?: "${meta.id}_enhanced.ome.zarr"
    output_zarr_link = new File(output_zarr.toString()).name
    """
    mkdir -p "${output_zarr}"
    ${Utils.shellLinkOutput(output_zarr)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        tapenade: "stub"
        zarrsmith: "stub"
    END_VERSIONS
    """
}
