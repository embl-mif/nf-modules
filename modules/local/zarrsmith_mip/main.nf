process ZARRSMITH_MIP {
    tag "${meta.id}"
    label 'process_medium'
    // `zarrsmith project` (ZarrSmith): the conda environment in environment.yml (ZarrSmith pinned to the timelapse_fuse
    // commit 23c15c8, for testing), also when Apptainer is enabled, as ZARRSMITH_CONVERSION.
    conda "${moduleDir}/environment.yml"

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

    def shellQuote = { value ->
        "'${value.toString().replace("'", "'\"'\"'")}'"
    }
    def input = Utils.normalizeOptionalText(meta.input_uri) ?: input_zarr
    def storageOptionsArg = Utils.storageOptionsArg(params.get('storage_options'))

    // Keep this script indented with spaces only: Nextflow dedents it, and stray tabs
    // leave the END_VERSIONS heredoc terminator indented, so bash never closes it.
    """
    # where this ran, added to the provenance step ZarrSmith writes into the image
    ${Utils.provenanceExport(task, workflow, nextflow, moduleDir)}
    out=${shellQuote(output_mip)}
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
            -i ${shellQuote(input)} \
            -z "${output_mip}" \
            ${storageOptionsArg}
    fi

    if [ ! -e ${shellQuote(output_mip)}/zarr.json ] && [ ! -e ${shellQuote(output_mip)}/.zgroup ]; then
        echo "ERROR: expected zarr store not found: ${output_mip}" >&2
        exit 1
    fi

    ${Utils.shellLinkOutput(output_mip)}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """
}
