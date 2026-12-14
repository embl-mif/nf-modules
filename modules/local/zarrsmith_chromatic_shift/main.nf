process ZARRSMITH_CHROMATIC_SHIFT {
    tag "${meta.id}"
    label 'process_medium'
    // `zarrsmith chromatic-shift` (ZarrSmith 0.7.1): the image params.zarrsmith_container
    // (conf/modules.config) when a container engine is enabled (Apptainer on the EMBL cluster),
    // otherwise the conda environment in environment.yml, the same file as the other ZarrSmith
    // modules. Conda is left out under a container engine (see ZARRSMITH_RESAMPLE).
    container (params.zarrsmith_conda ? null : params.zarrsmith_container)
    conda     ((workflow.containerEngine && !params.zarrsmith_conda) ? null : "${moduleDir}/environment.yml")

    input:
    tuple val(meta), path(input_zarr)

    output:
    tuple val(meta), path(output_zarr_link), emit: zarr
    tuple val(meta), path(report_link)     , emit: report, optional: true
    path "versions.yml"                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    output_zarr = meta.zarr_output ?: "${meta.id}_csc.ome.zarr"
    report_json = meta.report_output ?: "${meta.id}_chromatic_shift.json"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_zarr_link = new File(output_zarr.toString()).name
    report_link = new File(report_json.toString()).name

    def args = task.ext.args ?: ''

    def isPresent = { value ->
        value != null &&
        value.toString().trim() &&
        !['-1', 'none', 'null', 'nan'].contains(value.toString().trim().toLowerCase())
    }
    def isTrue = { value ->
        isPresent(value) && ['true', '1', 'yes', 'y'].contains(value.toString().trim().toLowerCase())
    }
    def shellQuote = { value ->
        "'${value.toString().replace("'", "'\"'\"'")}'"
    }

    // The reference, by name or index; a channel called DAPI unless the row says otherwise.
    def reference = isPresent(meta.chromatic_reference_channel) ? meta.chromatic_reference_channel.toString().trim() : 'DAPI'

    def commandParts = [
        'zarrsmith', 'chromatic-shift',
        '--input_path', shellQuote(input_zarr),
        '--zarr_path', shellQuote(output_zarr),
        '--report', shellQuote(report_json),
        '--reference_channel', shellQuote(reference)
    ]
    // Fixed shifts (one per channel, in the Z unit; positive moves a channel towards higher Z)
    // skip the estimate.
    if (isPresent(meta.chromatic_shifts)) {
        commandParts.add('--shifts')
        commandParts.addAll(meta.chromatic_shifts.toString().trim().split(/[\s,;]+/).findAll { it }.collect { shellQuote(it) })
    }
    [
        chromatic_max_shift: '--max_shift',
        chromatic_extent   : '--extent',
        chromatic_order    : '--order',
        chromatic_timepoint: '--timepoints',
        num_workers        : '--num_workers'
    ].each { key, option ->
        if (isPresent(meta[key])) {
            commandParts.addAll([option, shellQuote(meta[key].toString().trim())])
        }
    }
    if (isTrue(meta.chromatic_fail_on_warning)) {
        commandParts.add('--fail_on_warning')
    }

    def command = commandParts.join(' ')

    // Keep this script indented with spaces only: Nextflow dedents it, and stray tabs
    // leave the END_VERSIONS heredoc terminator indented, so bash never closes it.
    """
    # for ZarrSmith: where this ran (added to its provenance step) and the task's memory limit
    ${Utils.zarrsmithEnv(task, workflow, nextflow, moduleDir)}
    out=${shellQuote(output_zarr)}
    if [ -d "\$out" ] && { grep -q '"ome"' "\$out/zarr.json" 2>/dev/null || grep -q '"multiscales"' "\$out/.zattrs" 2>/dev/null; }; then
        echo "Output already exists, skipping the chromatic shift correction: ${output_zarr}"
    else
        if [ -e "\$out" ]; then
            echo "Incomplete output found (no OME metadata), removing: ${output_zarr}"
            rm -rf "\$out"
        fi
        mkdir -p "\$(dirname "\$out")" "\$(dirname ${shellQuote(report_json)})"
        ${command} ${args}
    fi

    if [ ! -e ${shellQuote(output_zarr)}/zarr.json ] && [ ! -e ${shellQuote(output_zarr)}/.zgroup ]; then
        echo "ERROR: expected zarr store not found: ${output_zarr}" >&2
        exit 1
    fi

    ${Utils.shellLinkOutput(output_zarr)}
    if [ -e ${shellQuote(report_json)} ]; then
        ${Utils.shellLinkOutput(report_json) ?: 'true'}
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """

    stub:
    output_zarr = meta.zarr_output ?: "${meta.id}_csc.ome.zarr"
    report_json = meta.report_output ?: "${meta.id}_chromatic_shift.json"
    output_zarr_link = new File(output_zarr.toString()).name
    report_link = new File(report_json.toString()).name
    """
    mkdir -p "${output_zarr}"
    ${Utils.shellLinkOutput(output_zarr)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}
