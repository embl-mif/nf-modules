process TAPENADE_INTENSITY_NORMALIZE {
    tag "${meta.id}"
    // Every corrected channel is held in memory as float32, plus tapenade's full-size temporaries.
    label 'process_high'
    // tapenade 1.0.2 (normalize_intensity) + ZarrSmith 0.7.1 (core), from the conda environment in
    // environment.yml only: there is no image with tapenade. The file is the same as the other
    // tapenade modules', so they all use one environment.
    conda "${moduleDir}/environment.yml"

    input:
    // mask_zarr: a label image of the same image (e.g. TAPENADE_MASK). labels_zarr: optional cell
    // labels (e.g. the merged Cellpose labels), or assets/NO_LABELS_ZARR to average the reference
    // over the whole mask. Staged apart in case the stores have the same name.
    tuple val(meta), path(input_zarr), path(mask_zarr, stageAs: 'mask/*'), path(labels_zarr, stageAs: 'labels/*')

    output:
    tuple val(meta), path(output_zarr_link), emit: zarr
    path "versions.yml"                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    output_zarr = meta.zarr_output ?: "${meta.id}_normalized.ome.zarr"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_zarr_link = new File(output_zarr.toString()).name

    def args = task.ext.args ?: ''

    def isPresent = { value ->
        value != null &&
        value.toString().trim() &&
        !['-1', 'none', 'null', 'nan'].contains(value.toString().trim().toLowerCase())
    }
    def shellQuote = { value ->
        "'${value.toString().replace("'", "'\"'\"'")}'"
    }

    // The reference, by name or index; a channel called DAPI unless the row says otherwise.
    def reference = isPresent(meta.normalize_reference_channel) ? meta.normalize_reference_channel.toString().trim() : 'DAPI'

    def commandParts = [
        'tapenade_intensity_normalize.py',
        '--input', shellQuote(input_zarr),
        '--mask', shellQuote(mask_zarr),
        '--output', shellQuote(output_zarr),
        '--reference_channel', shellQuote(reference)
    ]
    if (!labels_zarr.name.startsWith('NO_')) {
        commandParts.addAll(['--labels', shellQuote(labels_zarr)])
    }

    [
        normalize_channels        : '--channels',
        normalize_wavelengths     : '--wavelengths',
        normalize_resolution_level: '--level',
        normalize_sigma           : '--sigma',
        normalize_width           : '--width',
        normalize_smooth_channels : '--smooth_channels',
        normalize_smooth_sigma    : '--smooth_sigma',
        normalize_smooth_suffix   : '--smooth_suffix'
    ].each { key, option ->
        if (isPresent(meta[key])) {
            commandParts.addAll([option, shellQuote(meta[key].toString().trim())])
        }
    }

    def command = commandParts.join(' ')

    """
    mkdir -p "\$(dirname ${shellQuote(output_zarr)})"

    ${command} ${args}

    if [ ! -e ${shellQuote(output_zarr)}/zarr.json ] && [ ! -e ${shellQuote(output_zarr)}/.zgroup ]; then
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
    output_zarr = meta.zarr_output ?: "${meta.id}_normalized.ome.zarr"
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
