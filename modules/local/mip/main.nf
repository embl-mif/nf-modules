process MIP {
    tag "${meta.id}"
    label 'process_medium'
    // `zarrsmith project` (ZarrSmith 0.7.1): the image params.zarrsmith_container (conf/modules.config)
    // when a container engine is enabled (Apptainer on the EMBL cluster), otherwise the conda
    // environment in environment.yml. Conda is left out under a container engine: Nextflow would
    // otherwise build and activate the environment as well, since conda stays enabled for the
    // conda-only modules (CONVERSION).
    container (params.zarrsmith_conda ? null : params.zarrsmith_container)
    conda     ((workflow.containerEngine && !params.zarrsmith_conda) ? null : "${moduleDir}/environment.yml")

    input:
    // input_zarr: the image, or a NO_* sentinel when meta.input_uri gives it as a remote address
    // (https://, s3://, gs://), read in place with params.storage_options
    tuple val(meta), path(input_zarr)

    output:
    tuple val(meta), path(output_mip_link), emit: zarr
    path "versions.yml"                   , emit: versions

    script:
    output_mip = meta.zarr_output ?: "${meta.id}_mip.ome.zarr"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_mip_link = new File(output_mip.toString()).name

    def input = Utils.normalizeOptionalText(meta.input_uri) ?: input_zarr
    def storageOptionsArg = Utils.storageOptionsArg(params.get('storage_options'))

    // Keep this script indented with spaces only: Nextflow dedents it, and stray tabs
    // leave the END_VERSIONS heredoc terminator indented, so bash never closes it.
    """
    # for ZarrSmith: where this ran (added to its provenance step) and the task's memory limit
    ${Utils.zarrsmithEnv(task, workflow, nextflow, moduleDir)}
    out=${Utils.shellQuote(output_mip)}
    if [ -d "\$out" ] && { grep -q '"ome"' "\$out/zarr.json" 2>/dev/null || grep -q '"multiscales"' "\$out/.zattrs" 2>/dev/null; }; then
        echo "Output already exists, skipping mip: ${output_mip}"
    else
        if [ -e "\$out" ]; then
            echo "Incomplete output found (no OME metadata), removing: ${output_mip}"
            rm -rf "\$out"
        fi
        mkdir -p "\$(dirname "\$out")"

        # maximum intensity projection along z, on every pyramid level
        zarrsmith project \
            -i ${Utils.shellQuote(input)} \
            -z "${output_mip}" \
            ${storageOptionsArg}
    fi

    if [ ! -e ${Utils.shellQuote(output_mip)}/zarr.json ] && [ ! -e ${Utils.shellQuote(output_mip)}/.zgroup ]; then
        echo "ERROR: expected zarr store not found: ${output_mip}" >&2
        exit 1
    fi

    ${Utils.shellLinkOutput(output_mip)}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """

    stub:
    output_mip = meta.zarr_output ?: "${meta.id}_mip.ome.zarr"
    output_mip_link = new File(output_mip.toString()).name
    """
    mkdir -p ${Utils.shellQuote(output_mip)}
    touch ${Utils.shellQuote(output_mip)}/zarr.json
    ${Utils.shellLinkOutput(output_mip)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}
