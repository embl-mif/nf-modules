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

process TAPENADE_MASK {
    tag "${meta.id}"
    label 'process_medium'
    // tapenade 1.0.2 (compute_mask) + ZarrSmith 0.7.1 (core), from the conda environment in
    // environment.yml only: there is no image with tapenade.
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(input_zarr)

    output:
    tuple val(meta), path(output_zarr_link), emit: zarr
    path "versions.yml"                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    output_zarr = meta.zarr_output ?: "${meta.id}_mask.ome.zarr"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_zarr_link = new File(output_zarr.toString()).name

    def args = task.ext.args ?: ''

    // The channel to mask, by name or index; a channel called DAPI unless the row says otherwise.
    def channel = isPresent(meta.mask_channel) ? meta.mask_channel.toString().trim() : 'DAPI'

    def commandParts = [
        'tapenade_mask.py',
        '--input', Utils.shellQuote(input_zarr),
        '--output', Utils.shellQuote(output_zarr),
        '--channel', Utils.shellQuote(channel)
    ]

    commandParts.addAll(presentOptions(meta, [
        mask_resolution_level : '--level',
        mask_levels           : '--levels',
        mask_method           : '--method',
        mask_sigma_blur       : '--sigma_blur',
        mask_threshold_factor : '--threshold_factor',
        mask_threshold_value  : '--threshold_value',
        mask_keep_largest_cc  : '--keep_largest_cc',
        mask_registered_image : '--registered_image',
        mask_n_erosion_steps  : '--n_erosion_steps'
    ]))
    // "none" is a meaningful value here (no post-processing), so it is not dropped as "not set".
    def postProcessing = meta.mask_post_processing
    if (postProcessing != null && postProcessing.toString().trim()) {
        commandParts.addAll(['--post_processing', Utils.shellQuote(postProcessing.toString().trim().toLowerCase())])
    }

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
    output_zarr = meta.zarr_output ?: "${meta.id}_mask.ome.zarr"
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
